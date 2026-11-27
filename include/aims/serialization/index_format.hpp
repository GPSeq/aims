#pragma once

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "aims/build/index_builder.hpp"

namespace aims::serialization {

constexpr std::uint32_t index_magic = 0x534d4941U; // AIMS, little-endian byte order.
// Version 2: compact varint dictionary metadata, contiguous per-layer posting regions,
// v2 posting block codec, and an XXH64 checksum footer.
constexpr std::uint16_t index_format_version = 2;
constexpr std::uint64_t checksum_seed = 0;

/**
 * Whether a reader hashes the whole file against the checksum footer before exposing it.
 * Skip keeps all structural checks (header, offsets, sizes, varints, key order) and posting
 * decoders stay bounds-checked, so a corrupt file still cannot cause out-of-bounds reads; it
 * only stops detecting silent bit flips inside payload values. With mmap, Skip also avoids
 * faulting in every page of the index at load time.
 */
enum class ChecksumPolicy : std::uint8_t {
  Verify,
  Skip,
};

struct IndexHeader {
  std::uint32_t magic{index_magic};
  std::uint16_t version{index_format_version};
  std::uint16_t endian_marker{0x0102};
  std::uint32_t manifest_crc32{0};
  std::uint64_t metadata_offset{0};
  std::uint64_t router_directory_offset{0};
  std::uint64_t dictionary_directory_offset{0};
  std::uint64_t posting_directory_offset{0};
  std::uint64_t checksum_footer_offset{0};
};

[[nodiscard]] bool is_little_endian() noexcept;
[[nodiscard]] std::string describe_header(const IndexHeader& header);
void validate_header_or_throw(const IndexHeader& header);

void write_fixed_k_exact_index(const std::filesystem::path& path,
                               const build::FixedKIndex& index);
[[nodiscard]] build::FixedKIndex read_fixed_k_exact_index(const std::filesystem::path& path);

/**
 * @fn write_kmer_exact_index
 * @brief Serialize a KmerExactIndex to a checksum-protected binary index file.
 * @signature void write_kmer_exact_index(const std::filesystem::path& path, const build::KmerExactIndex& index);
 * @param path Output index path.
 * @param index K-mer exact index to serialize.
 * @throws std::runtime_error if the index is invalid or the file cannot be written.
 * @return None.
 */
void write_kmer_exact_index(const std::filesystem::path& path,
                            const build::KmerExactIndex& index);

/**
 * @fn read_kmer_exact_index
 * @brief Read a KmerExactIndex by copying compressed posting blocks into owned memory.
 * @signature build::KmerExactIndex read_kmer_exact_index(const std::filesystem::path& path);
 * @param path Input index path.
 * @throws std::runtime_error if the header, offsets, enum values, or checksum are invalid.
 * @return A KmerExactIndex with owned compressed posting blocks.
 */
[[nodiscard]] build::KmerExactIndex read_kmer_exact_index(
    const std::filesystem::path& path,
    ChecksumPolicy checksum_policy = ChecksumPolicy::Verify);

/**
 * @fn read_kmer_exact_index_mmap
 * @brief Read a KmerExactIndex with compressed posting blocks backed by an mmap file.
 * @signature build::KmerExactIndex read_kmer_exact_index_mmap(const std::filesystem::path& path, std::uint64_t decoded_block_cache_size);
 * @param path Input index path.
 * @param decoded_block_cache_size Maximum number of decoded posting blocks cached per posting store; zero disables caching.
 * @param checksum_policy Verify (default) or Skip the whole-file checksum; see ChecksumPolicy.
 * @throws std::runtime_error if mapping, validation, or parsing fails.
 * @return A KmerExactIndex whose posting blocks reference the mapped file.
 */
[[nodiscard]] build::KmerExactIndex read_kmer_exact_index_mmap(
    const std::filesystem::path& path,
    std::uint64_t decoded_block_cache_size = 0,
    ChecksumPolicy checksum_policy = ChecksumPolicy::Verify);

/**
 * Streaming writer for the version-2 k-mer index format.
 *
 * Unlike write_kmer_exact_index, it never needs a whole layer in memory: seeds are appended one
 * at a time in strictly increasing value order. Keys go straight to the output file; the
 * per-layer metadata stream and posting region are staged in temporary files (they follow the
 * keys in the format) and appended when the layer ends. The result is byte-identical to what
 * write_kmer_exact_index produces for the same content.
 */
class KmerIndexStreamWriter {
public:
  enum class Stage : std::uint8_t {
    AssembleLayer, // appending a layer's staged metadata and postings to the index file
    Checksum,      // hashing the finished file for the checksum footer
  };
  /** Called with (stage, bytes done, bytes total); at most every few hundred MB. */
  using ProgressCallback = std::function<void(Stage, std::uint64_t, std::uint64_t)>;

  /**
   * @param path Final index path; data is written to a temporary sibling and renamed on finish().
   * @param temp_dir Directory for per-layer staging files; empty means the output directory.
   */
  KmerIndexStreamWriter(const std::filesystem::path& path, std::filesystem::path temp_dir = {});
  ~KmerIndexStreamWriter();
  KmerIndexStreamWriter(const KmerIndexStreamWriter&) = delete;
  KmerIndexStreamWriter& operator=(const KmerIndexStreamWriter&) = delete;

  void write_preamble(std::uint64_t document_count,
                      std::uint64_t layer_count,
                      const std::string& source_uri,
                      const std::string& source_checksum,
                      const std::string& build_command,
                      std::span<const build::SequenceMetadata> sequences);
  void begin_layer(std::uint16_t k, std::uint64_t document_count);
  void append_seed(EncodedSeed value,
                   const index::SeedMetadata& metadata,
                   std::span<const std::uint8_t> encoded_block);
  void end_layer();
  /** Write the header and checksum footer and atomically install the index. */
  void finish();
  void set_progress_callback(ProgressCallback callback);

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace aims::serialization
