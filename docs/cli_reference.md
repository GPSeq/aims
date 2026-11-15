# AIMS CLI Reference

All current commands are k-mer exact-retrieval tools. They do not perform alignment.

## Build

```sh
aims_build --ref refs.fa --out index.aims --k 15,19,23,27,31 --threads 5
aims_build --ref refs.fa --out index.aims --k 15,19,23 --frequency-thresholds 2,16,128
```

Inputs may be FASTA or FASTQ. The index stores source URI, an FNV-1a file checksum, build command, sequence names, sequence lengths, compressed posting blocks, and per-k dictionaries.

`--frequency-thresholds rare,medium,hot` controls build-time collection-frequency classes. Seeds with `cf <= rare` are rare, `cf <= medium` are medium, `cf <= hot` are hot, and larger seeds are very-hot. These classes are stored in the index metadata.

`--threads N` parallelizes independent k layers during build. Values above `1` require configuring the project with `AIMS_ENABLE_OPENMP=ON`.

## Query

```sh
aims_query --index index.aims --query queries.fa --topk 10 --emit jsonl --out results.jsonl
```

Important options:

```text
--threads N
--mmap
--skip-checksum
--posting-cache-blocks N
--posting-cache-bytes N
--query-chunk-size N
--max-seeds N
--max-postings N
--max-candidates N
--hot-seed-threshold N
--hot-seed-class hot|very-hot
--hot-mode skip|doc-only
```

`--threads` preserves input-order output. `--mmap` keeps compressed posting blocks file-backed. `--skip-checksum` skips the whole-file XXH64 check at load (structural validation and bounds-checked decoding still apply), which with `--mmap` avoids faulting in the entire index up front. `--posting-cache-blocks` caches decoded posting blocks. `--hot-seed-threshold` applies a query-time collection-frequency cutoff. `--hot-seed-class` applies the build-time frequency class policy. `--hot-mode doc-only` uses hot seeds once per document/sequence/strand candidate instead of every coordinate.

Candidate strand is relative to the query, not an absolute reference annotation. It is `forward`
when query and reference occurrences have equal canonical orientation and `reverse` when they
differ. Posting budgets are based on logical posting-list sizes and yield the same retrieval plan
for cold and warm caches; byte and decode metrics continue to reflect physical cache behavior.
Query input is read in `--query-chunk-size` record batches, bounding input/result memory while
preserving input-order output. Concurrent requests for one uncached posting block share one decode.
Decoded blocks in active use are eviction-safe. A byte limit may be exceeded temporarily only
while all possible eviction candidates are active, and a block larger than the limit is not cached.

## Benchmark

```sh
aims_bench --ref refs.fa --query queries.fa --truth truth.tsv --k 15,19,23 --topk 10 --threads 3
```

Useful benchmark options:

```text
--mmap
--skip-checksum
--posting-cache-blocks N
--posting-cache-bytes N
--cache-mode disabled|cold|warm
--threads N
--repeats N
--query-metrics-out query_metrics.jsonl
--max-seeds N
--max-postings N
--max-candidates N
--hot-seed-threshold N
--hot-seed-class hot|very-hot
--hot-mode skip|doc-only
```

`aims_bench` emits one `BenchmarkResult` JSON object. When truth is provided, it reports top-1/top-5/top-10 recall and tie-aware variants (`top{1,5,10}_tie_aware_recall`). Tie-aware recall counts an expected document as a hit at N when fewer than N candidates beat it on (score, supporting seeds), so candidates that tie exactly and are ordered only by identifier (for example identical transcript isoforms) are not counted as misses, even when the tie group is larger than `--topk`. Load time, build time, query time, RSS, bytes read per query, and postings decoded per query are reported separately. `--threads` controls the internal index build and has the same OpenMP requirement as `aims_build`.

`disabled` performs streaming posting decode without an LRU. `cold` clears the configured LRU
before every measured query. `warm` performs one complete unmeasured query pass before timing.

## Inspect And Validate

```sh
aims_validate --index index.aims --mmap
aims_dump --index index.aims --mmap
```

Both commands validate the same checksum-protected binary format; `aims_dump` also accepts `--skip-checksum`. `aims_dump` prints source metadata, sequence metadata, and per-k layer summaries.
