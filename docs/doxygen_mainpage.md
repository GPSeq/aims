# AIMS API Documentation {#mainpage}

[![CMake tests](https://github.com/GPSeq/aims/actions/workflows/cmake-single-platform.yml/badge.svg?branch=main)](https://github.com/GPSeq/aims/actions/workflows/cmake-single-platform.yml)
[![Sanitizers CI](https://github.com/GPSeq/aims/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/GPSeq/aims/actions/workflows/ci.yml)
![C++20](https://img.shields.io/badge/C%2B%2B-20-00599C?logo=cplusplus&logoColor=white)
![CMake](https://img.shields.io/badge/CMake-%E2%89%A53.24-064F8C?logo=cmake&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)
[![Source](https://img.shields.io/badge/source-GitHub-181717?logo=github)](https://github.com/GPSeq/aims)

AIMS is a C++20 k-mer exact-retrieval research system for biological sequence collections.

The current public API centers on:

- `aims::build::build_kmer_exact` for multi-k index construction.
- `aims::serialization::write_kmer_exact_index` and `aims::serialization::read_kmer_exact_index_mmap` for stable index persistence, with `aims::serialization::ChecksumPolicy` controlling whole-file verification at load.
- `aims::query::search_kmer_exact` for exact candidate retrieval with compressed posting blocks, mmap loading, query budgets, and hot-kmer policies.
- `aims::instrumentation::QueryMetrics` for stage-labeled per-query metrics.

Further reading:

- [Architecture overview](architecture_overview.md)
- [Index file format](file_format.md)
- [CLI reference](cli_reference.md)
- [Benchmark philosophy](benchmark_philosophy.md)

The system is not an aligner. It reports exact seed-supported candidate retrieval metrics.
