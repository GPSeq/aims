#pragma once

#include <cstdint>
#include <filesystem>
#include <functional>
#include <span>
#include <string>
#include <vector>

#include "aims/build/index_builder.hpp"

namespace aims::build {

enum class ExternalBuildStage : std::uint8_t {
  ScanReference,  // pre-pass collecting sequence names and lengths; units: bases
  CollectKmers,   // extracting a layer's k-mers into the sort buffer; units: bases
  SpillRun,       // sorting a full buffer and writing it as a run; units: occurrences
  MergeRuns,      // k-way merge + posting encoding; units: occurrences
  AssembleLayer,  // appending staged layer data to the index; units: bytes
  Checksum,       // hashing the finished index; units: bytes
};

/**
 * One progress event. Each stage of a layer first reports done == 0 (stage start), then
 * periodic updates, then done == total (stage end). For ScanReference the total is unknown
 * up front and reported as 0 until the stage ends.
 */
struct ExternalBuildProgress {
  ExternalBuildStage stage{ExternalBuildStage::ScanReference};
  std::size_t layer_index{0}; // 0-based; meaningful for per-layer stages
  std::size_t layer_count{0};
  std::uint16_t k{0};
  std::uint64_t done{0};
  std::uint64_t total{0};
  std::uint64_t run_index{0}; // SpillRun only: 0-based run number
};

using ExternalBuildProgressCallback = std::function<void(const ExternalBuildProgress&)>;

/**
 * Settings for the bounded-memory (external sort) index build.
 *
 * The in-memory KmerExactIndexBuilder keeps one 16-byte record per k-mer occurrence for every
 * layer at once, so a 3 Gbp genome with five k values needs ~230 GB of RAM. The external build
 * instead processes one layer at a time, sorts occurrences inside a fixed-size buffer, spills
 * sorted runs to disk, and k-way merges them straight into the index file.
 */
struct ExternalBuildOptions {
  /** Size of the occurrence sort buffer. Input chunks and merge buffers come on top of this. */
  std::uint64_t memory_budget_bytes{std::uint64_t{4} << 30U};
  /** Directory for sorted runs and staging files; empty means the output file's directory. */
  std::filesystem::path temp_dir{};
  std::size_t max_records_per_chunk{1024};
  /** Input chunks are also cut by base count; a single larger record is still read whole. */
  std::size_t max_bases_per_chunk{std::size_t{64} << 20U};
  /** Optional progress observer, invoked on the calling thread. */
  ExternalBuildProgressCallback progress{};
};

struct ExternalBuildProvenance {
  std::string source_uri;
  std::string source_checksum;
  std::string build_command;
};

struct ExternalLayerSummary {
  std::uint16_t k{0};
  std::uint64_t occurrences{0};
  std::uint64_t distinct_seeds{0};
  std::uint64_t spilled_runs{0};
};

struct ExternalBuildSummary {
  std::uint64_t document_count{0};
  std::vector<ExternalLayerSummary> layers;
};

/**
 * @fn build_kmer_exact_index_file
 * @brief Build a multi-k exact k-mer index directly into an index file with bounded memory.
 * @param sequence_path FASTA or FASTQ reference file (read once per layer plus one pre-pass).
 * @param output_path Index file to create; the format is identical to write_kmer_exact_index.
 * @param k_values K-mer lengths, one layer each, written in the given order.
 * @param options Frequency thresholds and thread count (threads sort buffer slices in parallel).
 * @param external Memory budget, temporary directory and input chunking.
 * @param provenance Source URI, checksum and command line recorded in the index metadata.
 * @throws std::runtime_error on I/O failure, std::invalid_argument on bad options.
 * @return Per-layer occurrence and seed counts.
 */
[[nodiscard]] ExternalBuildSummary build_kmer_exact_index_file(
    const std::filesystem::path& sequence_path,
    const std::filesystem::path& output_path,
    std::span<const std::uint16_t> k_values,
    const KmerBuildOptions& options,
    const ExternalBuildOptions& external,
    const ExternalBuildProvenance& provenance);

} // namespace aims::build
