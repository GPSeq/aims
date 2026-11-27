# AIMS (Adaptive Information-per-Memory-access Seed Index)

[![CMake tests](https://github.com/GPSeq/aims/actions/workflows/cmake-single-platform.yml/badge.svg?branch=main)](https://github.com/GPSeq/aims/actions/workflows/cmake-single-platform.yml)
[![Sanitizers CI](https://github.com/GPSeq/aims/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/GPSeq/aims/actions/workflows/ci.yml)
![C++20](https://img.shields.io/badge/C%2B%2B-20-00599C?logo=cplusplus&logoColor=white)
![CMake](https://img.shields.io/badge/CMake-%E2%89%A53.24-064F8C?logo=cmake&logoColor=white)
![OpenMP](https://img.shields.io/badge/OpenMP-optional-5C2D91)
![Dependencies](https://img.shields.io/badge/dependencies-none-2E7D32)
![Python](https://img.shields.io/badge/Python-3-3776AB?logo=python&logoColor=white)
![Platform](https://img.shields.io/badge/platform-Linux-FCC624?logo=linux&logoColor=black)
[![Docs: Doxygen](https://github.com/GPSeq/aims/actions/workflows/docs.yml/badge.svg?branch=main)](https://gpseq.github.io/aims/)
![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)

AIMS is a C++20 research system for exact and adaptive biological sequence retrieval over large redundant DNA collections.

The current implementation is a stage-matched exact retrieval baseline. It builds a multi-k canonical k-mer index, stores coordinate-aware positional postings, orders query seeds by estimated information per byte accessed, accumulates candidate sequences, and emits per-query instrumentation.

Candidate strand is query-relative: `forward` means the query seed and reference occurrence have
the same orientation relative to their canonical k-mer, while `reverse` means their orientations
differ. It is not the reference occurrence's canonical strand by itself.

## Documentation

API documentation is generated with Doxygen and published to [gpseq.github.io/aims](https://gpseq.github.io/aims/) on every push to `main`. To build it locally (Graphviz is optional and adds include/class graphs):

```sh
doxygen Doxyfile                      # writes docs/doxygen/html/index.html
# or, via CMake when Doxygen is found:
cmake --build build --target aims_doxygen
```

## Current Stage

`comparison_stage=exact_retrieval`

This repository does not currently implement full downstream alignment. The active implementation path is k-mer exact retrieval with multi-k planning, compressed postings, mmap loading, and explicit instrumentation.

## Build

Debug builds enable sanitizers by default and are useful for development. Use Release for timing or large index builds.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Core checks remain active in every build type, including Release. Debug additionally enables
AddressSanitizer and UndefinedBehaviorSanitizer when supported.

ThreadSanitizer is available as a separate configuration because it cannot be combined with the
address/undefined sanitizer build:

```sh
cmake -S . -B build-tsan -DCMAKE_BUILD_TYPE=Debug -DAIMS_ENABLE_ASAN=OFF -DAIMS_ENABLE_TSAN=ON
cmake --build build-tsan --parallel
ctest --test-dir build-tsan --output-on-failure
```

Release build:

```sh
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DAIMS_ENABLE_ASAN=OFF
cmake --build build-release --parallel
ctest --test-dir build-release --output-on-failure
```

Optional OpenMP build support parallelizes sorting of k-mer occurrence buffers during index construction. `--threads N` only uses more than one worker when the binary was configured with `AIMS_ENABLE_OPENMP=ON`.

```sh
cmake -S . -B build-omp -DCMAKE_BUILD_TYPE=Release -DAIMS_ENABLE_ASAN=OFF -DAIMS_ENABLE_OPENMP=ON
cmake --build build-omp --parallel
```

On macOS with Homebrew `libomp`, CMake may need the runtime path explicitly:

```sh
brew install libomp
cmake -S . -B build-omp -DCMAKE_BUILD_TYPE=Release -DAIMS_ENABLE_ASAN=OFF -DAIMS_ENABLE_OPENMP=ON -DOpenMP_ROOT=/opt/homebrew/opt/libomp
```

## CLI Commands

Build a serialized exact k-mer index:

```sh
build-omp/aims_build --ref refs.fa --out index.aims --k 15,19,23,27,31 --threads 10
```

`aims_build` arguments:

| Argument | Required | Meaning |
| --- | --- | --- |
| `--ref refs.fa` | yes | FASTA or FASTQ reference file to index. |
| `--out index.aims` | yes | Output path for the serialized AIMS index. |
| `--k 15,19,23` | yes | Comma-separated k-mer lengths, each in `1..32`; each k becomes one independent layer. |
| `--chunk-size records` | no | Maximum input records per streaming chunk, default `1024`. Chunks are also cut at ~64 Mbp so genome-scale FASTA is never loaded whole. |
| `--frequency-thresholds rare,medium,hot` | no | Collection-frequency class thresholds stored in seed metadata; above hot is `very_hot`. |
| `--threads N` | no | OpenMP worker count used to sort k-mer buffers, default `1`; requires `AIMS_ENABLE_OPENMP=ON` for `N > 1`. |
| `--memory-gb GB` | no | Size of the k-mer sort buffer in GiB, default `4`. Peak RSS is this plus a few hundred MB (input chunk and merge buffers). |
| `--tmp-dir dir` | no | Directory for sorted runs and staging files, default: the output file's directory. Removed automatically when the build ends. |
| `--quiet` | no | Suppress step logging and progress bars; only the final summary lines are printed. |

`aims_build` uses a bounded-memory external sort: layers are built one at a time, occurrences that do not fit in `--memory-gb` are spilled to sorted runs (16 bytes per occurrence) and k-way merged straight into the index file. The output is byte-identical to the in-memory builder. The reference is read once per layer plus one metadata pass.

Progress is logged to stderr step by step: reference checksum, sequence scan, then for each layer k-mer collection, each spilled run, merge + posting encoding and layer write, and finally the index checksum. On a terminal each stage shows a live progress bar with throughput and ETA; when stderr is redirected to a file, progress is written as plain lines at every 10% instead:

```text
[aims_build 00:05] [3/7] building layer k=16 (layer 1/5)
    collecting k-mers  [##############................]  49%  1.52 Gbp / 3.10 Gbp  82.75 Mbp/s  ETA 00:19
[aims_build 00:21]     buffer full: sorting and writing run 1 (536.87 M occurrences)
```

Genome-scale example (hg38, five layers). Put `--out` and `--tmp-dir` on a fast local filesystem (on WSL, the Linux disk rather than `/mnt/c`):

```sh
build-omp/aims_build --ref hg38.fa --out ~/hg38_index.aims \
  --k 16,23,27,31,32 --threads 10 --memory-gb 8 --tmp-dir ~
```

Size planning: temporary runs need about `16 bytes x occurrences` of one layer (~50 GB for hg38), and the finished index is roughly 75–80 bytes per indexed base across five layers (chr21: 40 Mbp -> 3.2 GB; hg38 -> ~230 GB). Loading an index for querying currently builds in-memory dictionaries (~70 bytes per distinct seed; the chr21 index above needs ~15 GB RAM to load), so a full multi-k hg38 index needs far more RAM than it takes to build.

Query a serialized index:

```sh
build-release/aims_query --index index.aims --query queries.fa --topk 10 --emit jsonl --threads 4
```

`aims_query` arguments:

| Argument | Required | Meaning |
| --- | --- | --- |
| `--index index.aims` | yes | Serialized index produced by `aims_build` or the benchmark path. |
| `--query queries.fa` | yes | FASTA or FASTQ query records. |
| `--topk N` | no | Number of ranked candidates to emit per query, default `10`. |
| `--emit jsonl\|tsv` | no | Output format, default `jsonl`. |
| `--out path` | no | Write query metrics to a file instead of stdout. |
| `--mmap` | no | Memory-map the index so compressed posting blocks stay file-backed. |
| `--skip-checksum` | no | Skip the whole-file checksum at load; structural checks still apply. Fastest with `--mmap`. |
| `--posting-cache-blocks N` | no | Cache recently decoded posting blocks; trades memory for repeated-query speed. |
| `--posting-cache-bytes N` | no | Bound the decoded posting cache by bytes; combines with the block limit. |
| `--threads N` | no | Number of async query workers, default `1`. |
| `--query-chunk-size N` | no | Query records retained and processed at once, default `1024`. |
| `--max-seeds N` | no | Query seed budget; `0` means unlimited. |
| `--max-postings N` | no | Posting decode budget; `0` means unlimited. |
| `--max-candidates N` | no | Candidate accumulator budget; `0` means unlimited. |
| `--hot-seed-threshold N` | no | Skip or doc-only seeds above this collection-frequency threshold. |
| `--hot-seed-class hot\|very-hot` | no | Apply hot-seed policy using build-time frequency classes. |
| `--hot-mode skip\|doc-only` | no | Hot-seed policy, default `skip`. |

Validate and inspect an index:

```sh
build-release/aims_validate --index index.aims --mmap
build-release/aims_dump --index index.aims --mmap
```

`aims_validate` checks the checksum, offsets, k-mer layers, and reference metadata. `aims_dump` prints index metadata. Both accept `--index index.aims` and optional `--mmap`.

Run an end-to-end benchmark that builds an index, serializes it, reloads it, queries it, and emits one benchmark JSON object:

```sh
build-omp/aims_bench --ref refs.fa --query queries.fa --truth truth.tsv --k 15,19,23 --topk 10 --threads 3
```

`aims_bench` arguments:

| Argument | Required | Meaning |
| --- | --- | --- |
| `--ref refs.fa` | yes | FASTA or FASTQ reference file used to build the benchmark index. |
| `--query queries.fa` | yes | FASTA or FASTQ query records. |
| `--k 15,19,23` | yes | Comma-separated k-mer layers to build and query. |
| `--topk N` | no | Number of ranked candidates used for recall metrics, default `10`. |
| `--truth truth.tsv` | no | Truth table used for top-1/top-5/top-10 recall and their tie-aware variants. |
| `--dataset name` | no | Dataset label in the benchmark JSON, default `synthetic_kmer_fixture`. |
| `--mmap` | no | Reload the temporary serialized index through the mmap reader. |
| `--skip-checksum` | no | Skip the whole-file checksum when reloading; reported as `checksum_policy`. |
| `--posting-cache-blocks N` | no | Cache decoded posting blocks after loading. |
| `--posting-cache-bytes N` | no | Bound decoded posting cache memory in bytes. |
| `--cache-mode disabled\|cold\|warm` | no | Cache methodology; warm performs an unmeasured preload pass. |
| `--threads N` | no | OpenMP worker count for the internal index build, default `1`; requires OpenMP for `N > 1`. |
| `--repeats N` | no | Repeat the query workload, default `1`. |
| `--query-metrics-out path` | no | Write per-query metrics JSONL. |
| `--max-seeds N` | no | Query seed budget; `0` means unlimited. |
| `--max-postings N` | no | Posting decode budget; `0` means unlimited. |
| `--max-candidates N` | no | Candidate accumulator budget; `0` means unlimited. |
| `--hot-seed-threshold N` | no | Skip or doc-only seeds above this collection-frequency threshold. |
| `--hot-seed-class hot\|very-hot` | no | Apply hot-seed policy using build-time frequency classes. |
| `--hot-mode skip\|doc-only` | no | Hot-seed policy, default `skip`. |

Budget and hot-seed options keep the stage labeled as `exact_retrieval`, but they change the retrieval policy. Skipped hot seeds and budgeted skips are reported explicitly in the metrics.
Posting-budget decisions count logical postings and therefore do not change when a decoded-block
cache is cold or warm. The `postings_decoded` and `exact_bytes_read` instrumentation still reports
physical work, so those measurements can decrease on cache hits.

See [docs/cli_reference.md](docs/cli_reference.md) for all current k-mer options.

## Synthetic Fixture

```sh
build/aims_build --ref tests/data/kmer_refs.fa --out /tmp/aims_kmer_fixture.aims --k 5,7
build/aims_query --index /tmp/aims_kmer_fixture.aims --query tests/data/kmer_queries.fa --topk 3 --emit jsonl
build/aims_bench --ref tests/data/kmer_refs.fa --query tests/data/kmer_queries.fa --truth tests/data/kmer_truth.tsv --k 5,7 --topk 3
```

`aims_query` emits per-query metrics, per-k accounting, and structured `topk_results`. `aims_bench` emits an aggregate `BenchmarkResult` JSON object with top-1/top-5/top-10 recall when a truth TSV is provided. The `*_tie_aware_recall` fields do not penalise exact score ties broken only by identifier, such as identical transcript isoforms.

Generate a larger deterministic stress fixture:

```sh
python3 scripts/generate_synthetic_kmer_dataset.py --out-dir /tmp/aims_synth --documents 256 --length 5000 --queries 512 --query-length 250
build/aims_bench --ref /tmp/aims_synth/refs.fa --query /tmp/aims_synth/queries.fa --truth /tmp/aims_synth/truth.tsv --k 15,19,23 --topk 10
```
