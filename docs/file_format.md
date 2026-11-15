# AIMS File Format Sketch

The current CLI uses a checksum-validated binary `KmerExactIndex` for Phase 1 exact retrieval. The target production index format remains binary, memory-mappable, and organized into explicit directories for router, dictionary, posting, and hot-seed payloads.

## Target Binary Layout

```text
[magic][version][endianness][manifest_crc]
[global metadata]
[router directory]
[router payloads]
[dictionary directory]
[dictionary payloads]
[posting directory]
[posting payloads]
[hot-seed tables]
[checksums footer]
```

## Header Fields

1. `magic`
2. `version`
3. `endian_marker`
4. `manifest_crc32`
5. `metadata_offset`
6. `router_directory_offset`
7. `dictionary_directory_offset`
8. `posting_directory_offset`
9. `checksum_footer_offset`

Readers must reject unknown magic values, unsupported versions, inconsistent offsets, invalid enum values, and invalid checksum footers.
All length and offset checks are subtraction-based to avoid integer-wraparound accepting malformed
files. Posting decoders also reject out-of-range varints and coordinate delta overflow.

## Current KmerExactIndex Payload (format version 2)

The current baseline writer stores (all fixed-width integers little-endian, varints are LEB128):

1. global metadata: document count and number of k-mer layers, source URI/checksum, build command
2. reference sequence metadata: document ID, sequence ID, name, length
3. per layer:
   1. layer header: `k` (u16), seed family (u8), reserved (u8), document count (u64), seed count (u64)
   2. seed keys: `seed count` x u64 canonical values, strictly increasing (family and `k` come from the layer header)
   3. seed metadata: u64 byte length, then per seed `varint df`, `varint cf`, `u8 frequency class`, `varint encoded block size`; `cf` is also the block's posting count and block offsets are the prefix sums of the sizes
   4. posting region: u64 byte length, then all encoded posting blocks concatenated in seed order
4. checksum footer: XXH64 (seed 0) over the header and payload

Posting blocks store three varints per posting:

1. document ID: absolute for the first posting, otherwise the delta from the previous posting
2. sequence ID: the delta when the document repeats, otherwise `zigzag(sequence_id - document_id)`
3. `(position_part << 1) | strand`, where `position_part` is the delta when the sequence repeats and the absolute position otherwise

Version 1 files (fixed-width dictionary records, per-block directory entries, FNV-1a footer) are
rejected with `unsupported AIMS index version`; rebuild them with `aims_build`.

This format is exact retrieval only. It does not contain router summaries or alignment output.

## Loading Modes

The standard reader reads the file into one shared buffer and posting blocks reference it without per-block copies. The mmap reader keeps posting blocks as references into the mapped index file. Both decode blocks lazily during query execution. Both readers validate the same checksum footer before exposing the index.

Serialization uses a backing-store-neutral compressed-block view. An index loaded with either the
copy reader or mmap reader can therefore be serialized again without decoding and recompressing
its postings. The writer streams sections to a same-directory temporary file, backpatches the
header, computes the checksum over the finished header and payload, appends the footer, and then
atomically renames the completed file. It never constructs a second full index image in memory.
