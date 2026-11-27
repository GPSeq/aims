#include "aims/serialization/index_format.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <atomic>
#include <chrono>
#include <fstream>
#include <future>
#include <iterator>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <span>
#include <type_traits>
#include <vector>

#include "aims/io/mapped_file.hpp"

namespace aims::serialization {
namespace {

// Streaming XXH64. Byte-at-a-time FNV-1a ran at ~0.3 GB/s and dominated index loading; this
// processes four independent 64-bit lanes per 32-byte stripe.
class Xxh64 {
public:
  explicit Xxh64(std::uint64_t seed) noexcept
      : lanes_{seed + p1 + p2, seed + p2, seed, seed - p1}, seed_(seed) {}

  void update(std::span<const std::uint8_t> bytes) noexcept {
    const auto* data = bytes.data();
    auto size = bytes.size();
    total_ += size;
    if (buffered_ != 0) {
      const auto take = std::min<std::size_t>(size, stripe - buffered_);
      std::memcpy(buffer_.data() + buffered_, data, take);
      buffered_ += take;
      data += take;
      size -= take;
      if (buffered_ < stripe) {
        return;
      }
      consume_stripe(buffer_.data());
      buffered_ = 0;
    }
    while (size >= stripe) {
      consume_stripe(data);
      data += stripe;
      size -= stripe;
    }
    if (size != 0) {
      std::memcpy(buffer_.data(), data, size);
      buffered_ = size;
    }
  }

  [[nodiscard]] std::uint64_t finish() const noexcept {
    std::uint64_t hash = 0;
    if (total_ >= stripe) {
      hash = rotl(lanes_[0], 1) + rotl(lanes_[1], 7) + rotl(lanes_[2], 12) + rotl(lanes_[3], 18);
      for (const auto lane : lanes_) {
        hash ^= round(0, lane);
        hash = hash * p1 + p4;
      }
    } else {
      hash = seed_ + p5;
    }
    hash += total_;
    const auto* data = buffer_.data();
    auto size = buffered_;
    while (size >= 8U) {
      hash ^= round(0, load64(data));
      hash = rotl(hash, 27) * p1 + p4;
      data += 8;
      size -= 8;
    }
    if (size >= 4U) {
      hash ^= static_cast<std::uint64_t>(load32(data)) * p1;
      hash = rotl(hash, 23) * p2 + p3;
      data += 4;
      size -= 4;
    }
    while (size != 0) {
      hash ^= static_cast<std::uint64_t>(*data) * p5;
      hash = rotl(hash, 11) * p1;
      ++data;
      --size;
    }
    hash ^= hash >> 33U;
    hash *= p2;
    hash ^= hash >> 29U;
    hash *= p3;
    hash ^= hash >> 32U;
    return hash;
  }

private:
  static constexpr std::uint64_t p1 = 0x9E3779B185EBCA87ULL;
  static constexpr std::uint64_t p2 = 0xC2B2AE3D27D4EB4FULL;
  static constexpr std::uint64_t p3 = 0x165667B19E3779F9ULL;
  static constexpr std::uint64_t p4 = 0x85EBCA77C2B2AE63ULL;
  static constexpr std::uint64_t p5 = 0x27D4EB2F165667C5ULL;
  static constexpr std::size_t stripe = 32;

  static constexpr std::uint64_t rotl(std::uint64_t value, unsigned bits) noexcept {
    return (value << bits) | (value >> (64U - bits));
  }
  static constexpr std::uint64_t round(std::uint64_t acc, std::uint64_t input) noexcept {
    acc += input * p2;
    acc = rotl(acc, 31);
    return acc * p1;
  }
  static std::uint64_t load64(const std::uint8_t* data) noexcept {
    std::uint64_t value = 0;
    for (unsigned i = 0; i < 8; ++i) {
      value |= static_cast<std::uint64_t>(data[i]) << (8U * i);
    }
    return value;
  }
  static std::uint32_t load32(const std::uint8_t* data) noexcept {
    std::uint32_t value = 0;
    for (unsigned i = 0; i < 4; ++i) {
      value |= static_cast<std::uint32_t>(data[i]) << (8U * i);
    }
    return value;
  }
  void consume_stripe(const std::uint8_t* data) noexcept {
    for (std::size_t lane = 0; lane < 4; ++lane) {
      lanes_[lane] = round(lanes_[lane], load64(data + lane * 8U));
    }
  }

  std::array<std::uint64_t, 4> lanes_;
  std::array<std::uint8_t, stripe> buffer_{};
  std::size_t buffered_{0};
  std::uint64_t total_{0};
  std::uint64_t seed_;
};

std::uint64_t checksum_bytes(std::span<const std::uint8_t> bytes) noexcept {
  Xxh64 hasher(checksum_seed);
  hasher.update(bytes);
  return hasher.finish();
}

void append_varint(std::vector<std::uint8_t>& out, std::uint64_t value) {
  while (value >= 0x80U) {
    out.push_back(static_cast<std::uint8_t>((value & 0x7fU) | 0x80U));
    value >>= 7U;
  }
  out.push_back(static_cast<std::uint8_t>(value));
}

std::uint64_t read_varint(std::span<const std::uint8_t> bytes, std::size_t& offset) {
  std::uint64_t value = 0;
  for (std::uint32_t shift = 0; shift < 64U; shift += 7U) {
    if (offset >= bytes.size()) {
      throw std::runtime_error("truncated AIMS index varint");
    }
    const auto byte = bytes[offset++];
    if (shift == 63U && (byte & 0x7eU) != 0) {
      throw std::runtime_error("AIMS index varint exceeds uint64 range");
    }
    value |= static_cast<std::uint64_t>(byte & 0x7fU) << shift;
    if ((byte & 0x80U) == 0) {
      return value;
    }
  }
  throw std::runtime_error("invalid AIMS index varint");
}

template <typename UInt>
void write_le(std::ostream& out, UInt value) {
  static_assert(std::is_unsigned_v<UInt>);
  std::array<std::uint8_t, sizeof(UInt)> bytes{};
  for (std::size_t i = 0; i < sizeof(UInt); ++i) {
    bytes[i] = static_cast<std::uint8_t>((value >> (i * 8U)) & 0xffU);
  }
  out.write(reinterpret_cast<const char*>(bytes.data()),
            static_cast<std::streamsize>(bytes.size()));
  if (!out) {
    throw std::runtime_error("failed while writing AIMS index");
  }
}

template <typename UInt>
UInt read_le(std::span<const std::uint8_t> bytes, std::size_t& offset) {
  static_assert(std::is_unsigned_v<UInt>);
  if (offset > bytes.size() || sizeof(UInt) > bytes.size() - offset) {
    throw std::runtime_error("truncated AIMS index");
  }
  UInt value = 0;
  for (std::size_t i = 0; i < sizeof(UInt); ++i) {
    value = static_cast<UInt>(value | (static_cast<UInt>(bytes[offset + i]) << (i * 8U)));
  }
  offset += sizeof(UInt);
  return value;
}

void write_header(std::ostream& out, const IndexHeader& header) {
  write_le<std::uint32_t>(out, header.magic);
  write_le<std::uint16_t>(out, header.version);
  write_le<std::uint16_t>(out, header.endian_marker);
  write_le<std::uint32_t>(out, header.manifest_crc32);
  write_le<std::uint64_t>(out, header.metadata_offset);
  write_le<std::uint64_t>(out, header.router_directory_offset);
  write_le<std::uint64_t>(out, header.dictionary_directory_offset);
  write_le<std::uint64_t>(out, header.posting_directory_offset);
  write_le<std::uint64_t>(out, header.checksum_footer_offset);
}

void write_bytes(std::ostream& out, std::span<const std::uint8_t> bytes) {
  constexpr std::size_t max_chunk = 1U << 30U;
  while (!bytes.empty()) {
    const auto chunk_size = std::min(bytes.size(), max_chunk);
    out.write(reinterpret_cast<const char*>(bytes.data()),
              static_cast<std::streamsize>(chunk_size));
    if (!out) {
      throw std::runtime_error("failed while writing AIMS index payload");
    }
    bytes = bytes.subspan(chunk_size);
  }
}

void write_string(std::ostream& out, const std::string& value) {
  write_le<std::uint64_t>(out, value.size());
  write_bytes(out, std::span<const std::uint8_t>(
                       reinterpret_cast<const std::uint8_t*>(value.data()), value.size()));
}

IndexHeader read_header(std::span<const std::uint8_t> bytes, std::size_t& offset) {
  IndexHeader header;
  header.magic = read_le<std::uint32_t>(bytes, offset);
  header.version = read_le<std::uint16_t>(bytes, offset);
  header.endian_marker = read_le<std::uint16_t>(bytes, offset);
  header.manifest_crc32 = read_le<std::uint32_t>(bytes, offset);
  header.metadata_offset = read_le<std::uint64_t>(bytes, offset);
  header.router_directory_offset = read_le<std::uint64_t>(bytes, offset);
  header.dictionary_directory_offset = read_le<std::uint64_t>(bytes, offset);
  header.posting_directory_offset = read_le<std::uint64_t>(bytes, offset);
  header.checksum_footer_offset = read_le<std::uint64_t>(bytes, offset);
  return header;
}

FrequencyClass frequency_class_from_byte(std::uint8_t value) {
  switch (value) {
  case 0:
    return FrequencyClass::Rare;
  case 1:
    return FrequencyClass::Medium;
  case 2:
    return FrequencyClass::Hot;
  case 3:
    return FrequencyClass::VeryHot;
  default:
    throw std::runtime_error("invalid frequency class in AIMS index");
  }
}

SeedFamily seed_family_from_byte(std::uint8_t value) {
  switch (value) {
  case 0:
    return SeedFamily::Kmer;
  case 1:
    return SeedFamily::Syncmer;
  case 2:
    return SeedFamily::Strobemer;
  default:
    throw std::runtime_error("invalid seed family in AIMS index");
  }
}

std::shared_ptr<const std::vector<std::uint8_t>> read_file(const std::filesystem::path& path) {
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  if (!in) {
    throw std::runtime_error("failed to open AIMS index: " + path.string());
  }
  const auto end = in.tellg();
  if (end < 0) {
    throw std::runtime_error("failed to size AIMS index: " + path.string());
  }
  auto bytes = std::make_shared<std::vector<std::uint8_t>>(static_cast<std::size_t>(end));
  in.seekg(0);
  in.read(reinterpret_cast<char*>(bytes->data()), static_cast<std::streamsize>(bytes->size()));
  if (!in) {
    throw std::runtime_error("failed while reading AIMS index: " + path.string());
  }
  return bytes;
}

std::string read_string(std::span<const std::uint8_t> bytes, std::size_t& offset) {
  const auto size = read_le<std::uint64_t>(bytes, offset);
  if (size > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max()) ||
      offset > bytes.size() || static_cast<std::size_t>(size) > bytes.size() - offset) {
    throw std::runtime_error("truncated string in AIMS index");
  }
  std::string value(reinterpret_cast<const char*>(bytes.data() + offset),
                    static_cast<std::size_t>(size));
  offset += static_cast<std::size_t>(size);
  return value;
}

build::KmerExactIndex parse_kmer_exact_index(std::span<const std::uint8_t> bytes,
                                             std::shared_ptr<const void> block_owner,
                                             std::uint64_t decoded_block_cache_size,
                                             ChecksumPolicy checksum_policy) {
  if (bytes.size() < 60) {
    throw std::runtime_error("AIMS index is too small");
  }

  std::size_t offset = 0;
  const auto header = read_header(bytes, offset);
  validate_header_or_throw(header);

  if (header.metadata_offset != offset) {
    throw std::runtime_error("unexpected AIMS metadata offset");
  }
  if (header.checksum_footer_offset >
          static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
    throw std::runtime_error("AIMS checksum footer offset is too large for this platform");
  }
  const auto footer_offset = static_cast<std::size_t>(header.checksum_footer_offset);
  if (footer_offset > bytes.size() || bytes.size() - footer_offset != sizeof(std::uint64_t)) {
    throw std::runtime_error("invalid AIMS checksum footer offset");
  }

  if (checksum_policy == ChecksumPolicy::Verify) {
    std::size_t checksum_offset = footer_offset;
    const auto stored_checksum = read_le<std::uint64_t>(bytes, checksum_offset);
    const auto computed_checksum =
        checksum_bytes(std::span<const std::uint8_t>(bytes.data(), footer_offset));
    if (stored_checksum != computed_checksum) {
      throw std::runtime_error("AIMS index checksum validation failed");
    }
  }

  build::KmerExactIndex index;
  index.document_count = read_le<std::uint64_t>(bytes, offset);
  const auto layer_count = read_le<std::uint64_t>(bytes, offset);
  index.source_uri = read_string(bytes, offset);
  index.source_checksum = read_string(bytes, offset);
  index.build_command = read_string(bytes, offset);
  const auto sequence_count = read_le<std::uint64_t>(bytes, offset);
  if (layer_count == 0) {
    throw std::runtime_error("AIMS k-mer index contains no layers");
  }

  if (sequence_count > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
    throw std::runtime_error("AIMS sequence metadata is too large for this platform");
  }
  index.sequences.reserve(static_cast<std::size_t>(sequence_count));
  for (std::uint64_t i = 0; i < sequence_count; ++i) {
    build::SequenceMetadata sequence;
    sequence.document_id = read_le<std::uint32_t>(bytes, offset);
    sequence.sequence_id = read_le<std::uint64_t>(bytes, offset);
    sequence.length = read_le<std::uint64_t>(bytes, offset);
    sequence.name = read_string(bytes, offset);
    index.sequences.push_back(std::move(sequence));
  }

  if (header.dictionary_directory_offset != offset) {
    throw std::runtime_error("unexpected AIMS dictionary offset");
  }

  if (layer_count > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
    throw std::runtime_error("AIMS layer count is too large for this platform");
  }
  index.layers.reserve(static_cast<std::size_t>(layer_count));
  // Dictionary hash tables are built after parsing, one thread per layer: construction is
  // dominated by random-access cache misses, so layers overlap well.
  std::vector<std::vector<SeedKey>> pending_keys;
  std::vector<std::vector<index::SeedMetadata>> pending_metadata;

  for (std::uint64_t layer_index = 0; layer_index < layer_count; ++layer_index) {
    build::FixedKIndex layer;
    layer.k = read_le<std::uint16_t>(bytes, offset);
    const auto family = seed_family_from_byte(read_le<std::uint8_t>(bytes, offset));
    static_cast<void>(read_le<std::uint8_t>(bytes, offset));
    layer.document_count = read_le<std::uint64_t>(bytes, offset);
    const auto seed_count = read_le<std::uint64_t>(bytes, offset);
    if (seed_count > (bytes.size() - offset) / sizeof(std::uint64_t)) {
      throw std::runtime_error("AIMS dictionary is truncated");
    }
    const auto count = static_cast<std::size_t>(seed_count);

    // Fixed-width sorted seed values.
    std::vector<SeedKey> keys;
    keys.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
      std::uint64_t value = 0;
      const auto* data = bytes.data() + offset + i * sizeof(std::uint64_t);
      for (unsigned b = 0; b < 8U; ++b) {
        value |= static_cast<std::uint64_t>(data[b]) << (8U * b);
      }
      if (i != 0 && value <= keys.back().value) {
        throw std::runtime_error("AIMS dictionary keys are not strictly increasing");
      }
      keys.push_back(SeedKey{.value = value, .family = family, .k = layer.k});
    }
    offset += count * sizeof(std::uint64_t);

    // Varint metadata stream: df, cf (== posting count), frequency class, encoded block size.
    const auto metadata_bytes = read_le<std::uint64_t>(bytes, offset);
    if (metadata_bytes > bytes.size() - offset) {
      throw std::runtime_error("AIMS seed metadata is truncated");
    }
    const auto metadata_span =
        bytes.subspan(offset, static_cast<std::size_t>(metadata_bytes));
    std::size_t metadata_offset = 0;
    std::vector<index::SeedMetadata> metadata;
    std::vector<std::uint64_t> block_offsets;
    std::vector<std::uint64_t> posting_counts;
    metadata.reserve(count);
    block_offsets.reserve(count + 1U);
    posting_counts.reserve(count);
    block_offsets.push_back(0);
    for (std::size_t i = 0; i < count; ++i) {
      auto item = index::SeedMetadata{};
      item.document_frequency = read_varint(metadata_span, metadata_offset);
      item.collection_frequency = read_varint(metadata_span, metadata_offset);
      if (metadata_offset >= metadata_span.size()) {
        throw std::runtime_error("AIMS seed metadata is truncated");
      }
      item.frequency_class = frequency_class_from_byte(metadata_span[metadata_offset++]);
      item.estimated_posting_bytes = read_varint(metadata_span, metadata_offset);
      if (item.document_frequency > item.collection_frequency ||
          item.estimated_posting_bytes >
              std::numeric_limits<std::uint64_t>::max() - block_offsets.back()) {
        throw std::runtime_error("invalid AIMS seed metadata");
      }
      block_offsets.push_back(block_offsets.back() + item.estimated_posting_bytes);
      posting_counts.push_back(item.collection_frequency);
      metadata.push_back(item);
    }
    if (metadata_offset != metadata_span.size()) {
      throw std::runtime_error("unexpected trailing AIMS seed metadata");
    }
    offset += static_cast<std::size_t>(metadata_bytes);

    if (layer_index == 0 && header.posting_directory_offset != offset) {
      throw std::runtime_error("unexpected AIMS posting directory offset");
    }
    const auto region_bytes = read_le<std::uint64_t>(bytes, offset);
    if (region_bytes > bytes.size() - offset || region_bytes != block_offsets.back()) {
      throw std::runtime_error("AIMS posting region size mismatch");
    }
    pending_keys.push_back(std::move(keys));
    pending_metadata.push_back(std::move(metadata));
    layer.postings.build_contiguous_ref(block_owner, bytes.data() + offset,
                                        std::move(block_offsets), std::move(posting_counts));
    offset += static_cast<std::size_t>(region_bytes);
    layer.postings.set_cache_limit(decoded_block_cache_size);
    index.layers.push_back(std::move(layer));
  }
  if (offset != footer_offset) {
    throw std::runtime_error("unexpected trailing payload before AIMS checksum footer");
  }

  const auto build_dictionary = [&](std::size_t i) {
    index.layers[i].dictionary.build(std::move(pending_keys[i]), std::move(pending_metadata[i]));
  };
  if (index.layers.size() == 1) {
    build_dictionary(0);
  } else {
    std::vector<std::future<void>> builds;
    builds.reserve(index.layers.size());
    for (std::size_t i = 0; i < index.layers.size(); ++i) {
      builds.push_back(std::async(std::launch::async, build_dictionary, i));
    }
    for (auto& build : builds) {
      build.get();
    }
  }
  return index;
}

std::uint64_t output_offset(std::ostream& out) {
  const auto position = out.tellp();
  if (position < 0) {
    throw std::runtime_error("failed to determine AIMS index output offset");
  }
  return static_cast<std::uint64_t>(position);
}

std::filesystem::path temporary_index_path(const std::filesystem::path& destination) {
  static std::atomic<std::uint64_t> counter{0};
  const auto stamp = static_cast<std::uint64_t>(
      std::chrono::steady_clock::now().time_since_epoch().count());
  const auto parent = destination.has_parent_path() ? destination.parent_path()
                                                     : std::filesystem::path{"."};
  const auto base = destination.filename().string();
  for (std::uint64_t attempt = 0; attempt < 100; ++attempt) {
    const auto suffix = stamp + counter.fetch_add(1, std::memory_order_relaxed) + attempt;
    auto candidate = parent / (base + ".tmp." + std::to_string(suffix));
    if (!std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  throw std::runtime_error("failed to allocate a temporary AIMS index path");
}

class TemporaryIndexGuard {
public:
  explicit TemporaryIndexGuard(std::filesystem::path path) : path_(std::move(path)) {}
  ~TemporaryIndexGuard() {
    if (!committed_) {
      std::error_code ignored;
      std::filesystem::remove(path_, ignored);
    }
  }

  TemporaryIndexGuard(const TemporaryIndexGuard&) = delete;
  TemporaryIndexGuard& operator=(const TemporaryIndexGuard&) = delete;

  [[nodiscard]] const std::filesystem::path& path() const noexcept { return path_; }
  void commit() noexcept { committed_ = true; }

private:
  std::filesystem::path path_;
  bool committed_{false};
};

// Reports (bytes done, bytes total) every progress_interval_bytes and once at the end.
using ByteProgress = std::function<void(std::uint64_t, std::uint64_t)>;
constexpr std::uint64_t progress_interval_bytes = std::uint64_t{256} << 20U;

std::uint64_t checksum_file(const std::filesystem::path& path, const ByteProgress& progress = {}) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw std::runtime_error("failed to reopen temporary AIMS index for checksum");
  }
  std::error_code size_error;
  const auto total = static_cast<std::uint64_t>(std::filesystem::file_size(path, size_error));
  Xxh64 hasher(checksum_seed);
  std::vector<char> buffer(1U << 22U);
  std::uint64_t done = 0;
  std::uint64_t next_report = progress_interval_bytes;
  if (progress) {
    progress(0, total);
  }
  while (in) {
    in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    const auto count = in.gcount();
    hasher.update(std::span<const std::uint8_t>(
        reinterpret_cast<const std::uint8_t*>(buffer.data()), static_cast<std::size_t>(count)));
    done += static_cast<std::uint64_t>(count);
    if (progress && done >= next_report) {
      progress(done, total);
      next_report = done + progress_interval_bytes;
    }
  }
  if (progress) {
    progress(done, total);
  }
  if (!in.eof()) {
    throw std::runtime_error("failed while checksumming temporary AIMS index");
  }
  return hasher.finish();
}

void flush_buffer(std::ostream& out, std::vector<std::uint8_t>& buffer) {
  write_bytes(out, buffer);
  buffer.clear();
}

constexpr std::size_t stream_buffer_flush_bytes = 8U << 20U;

void append_file_contents(std::ostream& out, const std::filesystem::path& path,
                          std::uint64_t expected_bytes, const ByteProgress& progress = {},
                          std::uint64_t progress_base = 0, std::uint64_t progress_total = 0) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw std::runtime_error("failed to reopen AIMS staging file: " + path.string());
  }
  std::vector<char> buffer(8U << 20U);
  std::uint64_t copied = 0;
  while (in) {
    in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    const auto count = in.gcount();
    if (count <= 0) {
      break;
    }
    out.write(buffer.data(), count);
    if (!out) {
      throw std::runtime_error("failed while writing AIMS index payload");
    }
    const auto before = copied;
    copied += static_cast<std::uint64_t>(count);
    if (progress && before / progress_interval_bytes != copied / progress_interval_bytes) {
      progress(progress_base + copied, progress_total);
    }
  }
  if (!in.eof() || copied != expected_bytes) {
    throw std::runtime_error("failed while copying AIMS staging file: " + path.string());
  }
}

void install_index_with_checksum(TemporaryIndexGuard& temporary,
                                 const std::filesystem::path& path,
                                 const ByteProgress& progress = {}) {
  const auto checksum = checksum_file(temporary.path(), progress);
  std::ofstream footer(temporary.path(), std::ios::binary | std::ios::app);
  if (!footer) {
    throw std::runtime_error("failed to append AIMS index checksum");
  }
  write_le<std::uint64_t>(footer, checksum);
  footer.close();
  if (!footer) {
    throw std::runtime_error("failed to append AIMS index checksum");
  }

  std::error_code rename_error;
  std::filesystem::rename(temporary.path(), path, rename_error);
  if (rename_error) {
    throw std::runtime_error("failed to install AIMS index atomically: " +
                             rename_error.message());
  }
  temporary.commit();
}

void write_index_streaming(const std::filesystem::path& path,
                           std::uint64_t document_count,
                           const std::string& source_uri,
                           const std::string& source_checksum,
                           const std::string& build_command,
                           std::span<const build::SequenceMetadata> sequences,
                           std::span<const build::FixedKIndex> layers) {
  if (!is_little_endian()) {
    throw std::runtime_error("AIMS index writer currently requires little-endian host order");
  }
  if (layers.empty()) {
    throw std::runtime_error("KmerExactIndex requires at least one k-mer layer");
  }
  for (const auto& layer : layers) {
    if (layer.dictionary.size() != layer.postings.size()) {
      throw std::runtime_error("dictionary and posting store size mismatch");
    }
  }

  TemporaryIndexGuard temporary(temporary_index_path(path));
  std::ofstream out(temporary.path(), std::ios::binary | std::ios::trunc);
  if (!out) {
    throw std::runtime_error("failed to open temporary AIMS index: " +
                             temporary.path().string());
  }

  constexpr std::uint64_t header_size = 52;
  std::array<std::uint8_t, header_size> placeholder{};
  write_bytes(out, placeholder);

  IndexHeader header;
  header.metadata_offset = header_size;
  header.router_directory_offset = 0;
  write_le<std::uint64_t>(out, document_count);
  write_le<std::uint64_t>(out, layers.size());
  write_string(out, source_uri);
  write_string(out, source_checksum);
  write_string(out, build_command);
  write_le<std::uint64_t>(out, sequences.size());
  for (const auto& sequence : sequences) {
    write_le<std::uint32_t>(out, sequence.document_id);
    write_le<std::uint64_t>(out, sequence.sequence_id);
    write_le<std::uint64_t>(out, sequence.length);
    write_string(out, sequence.name);
  }

  header.dictionary_directory_offset = output_offset(out);
  bool posting_offset_set = false;
  std::vector<std::uint8_t> metadata_stream;
  for (const auto& layer : layers) {
    const auto keys = layer.dictionary.keys();
    const auto family = keys.empty() ? SeedFamily::Kmer : keys.front().family;
    write_le<std::uint16_t>(out, layer.k);
    write_le<std::uint8_t>(out, static_cast<std::uint8_t>(family));
    write_le<std::uint8_t>(out, 0);
    write_le<std::uint64_t>(out, layer.document_count);
    write_le<std::uint64_t>(out, keys.size());

    // Keys: the layer header carries family and k, so only the 64-bit value is stored.
    std::vector<std::uint8_t> key_bytes;
    key_bytes.reserve(keys.size() * sizeof(std::uint64_t));
    for (const auto& key : keys) {
      if (key.family != family || key.k != layer.k) {
        throw std::runtime_error("AIMS layer contains seeds from another family or k");
      }
      for (unsigned b = 0; b < 8U; ++b) {
        key_bytes.push_back(static_cast<std::uint8_t>(key.value >> (8U * b)));
      }
    }
    write_bytes(out, key_bytes);

    metadata_stream.clear();
    std::uint64_t region_bytes = 0;
    for (std::size_t i = 0; i < keys.size(); ++i) {
      const auto& metadata = layer.dictionary.metadata(static_cast<SeedId>(i));
      const auto block = layer.postings.encoded_block(static_cast<SeedId>(i));
      if (layer.postings.posting_count(static_cast<SeedId>(i)) !=
          metadata.collection_frequency) {
        throw std::runtime_error("posting count does not match seed collection frequency");
      }
      append_varint(metadata_stream, metadata.document_frequency);
      append_varint(metadata_stream, metadata.collection_frequency);
      metadata_stream.push_back(static_cast<std::uint8_t>(metadata.frequency_class));
      append_varint(metadata_stream, block.size());
      region_bytes += block.size();
    }
    write_le<std::uint64_t>(out, metadata_stream.size());
    write_bytes(out, metadata_stream);

    if (!posting_offset_set) {
      header.posting_directory_offset = output_offset(out);
      posting_offset_set = true;
    }
    write_le<std::uint64_t>(out, region_bytes);
    // Blocks are contiguous in id order in every PostingStore backing.
    const auto region = layer.postings.encoded_region();
    const auto block_offsets = layer.postings.block_offsets();
    if (region.size() == region_bytes && block_offsets.size() == keys.size() + 1U) {
      write_bytes(out, region);
    } else {
      for (std::size_t i = 0; i < keys.size(); ++i) {
        write_bytes(out, layer.postings.encoded_block(static_cast<SeedId>(i)));
      }
    }
  }

  header.checksum_footer_offset = output_offset(out);
  out.seekp(0);
  write_header(out, header);
  out.flush();
  if (!out) {
    throw std::runtime_error("failed to finalize temporary AIMS index");
  }
  out.close();

  install_index_with_checksum(temporary, path);
}

} // namespace

bool is_little_endian() noexcept {
  const std::uint16_t value = 0x0001;
  return *reinterpret_cast<const std::uint8_t*>(&value) == 0x01;
}

std::string describe_header(const IndexHeader& header) {
  std::ostringstream out;
  out << "magic=0x" << std::hex << header.magic << std::dec
      << " version=" << header.version
      << " endian_marker=0x" << std::hex << header.endian_marker << std::dec
      << " manifest_crc32=" << header.manifest_crc32;
  return out.str();
}

void validate_header_or_throw(const IndexHeader& header) {
  if (header.magic != index_magic) {
    throw std::runtime_error("invalid AIMS index magic");
  }
  if (header.version != index_format_version) {
    throw std::runtime_error("unsupported AIMS index version");
  }
  if (header.endian_marker != 0x0102) {
    throw std::runtime_error("unexpected AIMS endian marker");
  }
}

void write_fixed_k_exact_index(const std::filesystem::path& path,
                               const build::FixedKIndex& index) {
  write_index_streaming(path, index.document_count, {}, {}, {}, {},
                        std::span<const build::FixedKIndex>(&index, 1));
}

build::FixedKIndex read_fixed_k_exact_index(const std::filesystem::path& path) {
  auto index = read_kmer_exact_index(path);
  if (index.layers.empty()) {
    throw std::runtime_error("AIMS k-mer index contains no layers");
  }
  return std::move(index.layers.front());
}

void write_kmer_exact_index(const std::filesystem::path& path,
                            const build::KmerExactIndex& index) {
  write_index_streaming(path, index.document_count, index.source_uri, index.source_checksum,
                        index.build_command, index.sequences, index.layers);
}

build::KmerExactIndex read_kmer_exact_index(const std::filesystem::path& path,
                                            ChecksumPolicy checksum_policy) {
  // Posting blocks reference the shared file buffer directly; nothing is copied per block.
  auto bytes = read_file(path);
  const std::span<const std::uint8_t> view(*bytes);
  return parse_kmer_exact_index(view, std::move(bytes), 0, checksum_policy);
}

build::KmerExactIndex read_kmer_exact_index_mmap(const std::filesystem::path& path,
                                                 std::uint64_t decoded_block_cache_size,
                                                 ChecksumPolicy checksum_policy) {
  auto mapped = std::make_shared<io::MappedFile>(path);
  std::shared_ptr<const void> owner = mapped;
  return parse_kmer_exact_index(mapped->bytes(), std::move(owner), decoded_block_cache_size,
                                checksum_policy);
}


struct KmerIndexStreamWriter::Impl {
  Impl(const std::filesystem::path& path, std::filesystem::path temp_dir)
      : final_path(path),
        temporary(temporary_index_path(path)),
        staging_dir(temp_dir.empty()
                        ? (path.has_parent_path() ? path.parent_path() : std::filesystem::path{"."})
                        : std::move(temp_dir)) {}

  ~Impl() {
    metadata_out.close();
    region_out.close();
    out.close();
    remove_staging();
  }

  Impl(const Impl&) = delete;
  Impl& operator=(const Impl&) = delete;

  void remove_staging() noexcept {
    for (auto* staged : {&metadata_path, &region_path}) {
      if (!staged->empty()) {
        std::error_code ignored;
        std::filesystem::remove(*staged, ignored);
        staged->clear();
      }
    }
  }

  std::filesystem::path final_path;
  TemporaryIndexGuard temporary;
  std::filesystem::path staging_dir;
  std::filesystem::path metadata_path;
  std::filesystem::path region_path;
  std::ofstream out;
  std::ofstream metadata_out;
  std::ofstream region_out;
  std::vector<std::uint8_t> key_buffer;
  std::vector<std::uint8_t> metadata_buffer;
  std::vector<std::uint8_t> region_buffer;
  IndexHeader header;
  std::uint64_t layers_expected{0};
  std::uint64_t layers_written{0};
  std::uint64_t layer_seed_count{0};
  std::uint64_t layer_seed_count_offset{0};
  std::uint64_t metadata_bytes{0};
  std::uint64_t region_bytes{0};
  EncodedSeed last_value{0};
  bool preamble_written{false};
  bool in_layer{false};
  bool posting_offset_set{false};
  bool finished{false};
  KmerIndexStreamWriter::ProgressCallback progress{};
};

KmerIndexStreamWriter::KmerIndexStreamWriter(const std::filesystem::path& path,
                                             std::filesystem::path temp_dir)
    : impl_(std::make_unique<Impl>(path, std::move(temp_dir))) {
  if (!is_little_endian()) {
    throw std::runtime_error("AIMS index writer currently requires little-endian host order");
  }
  impl_->out.open(impl_->temporary.path(), std::ios::binary | std::ios::trunc);
  if (!impl_->out) {
    throw std::runtime_error("failed to open temporary AIMS index: " +
                             impl_->temporary.path().string());
  }
}

KmerIndexStreamWriter::~KmerIndexStreamWriter() = default;

void KmerIndexStreamWriter::write_preamble(std::uint64_t document_count,
                                           std::uint64_t layer_count,
                                           const std::string& source_uri,
                                           const std::string& source_checksum,
                                           const std::string& build_command,
                                           std::span<const build::SequenceMetadata> sequences) {
  auto& s = *impl_;
  if (s.preamble_written) {
    throw std::logic_error("AIMS index preamble already written");
  }
  if (layer_count == 0) {
    throw std::runtime_error("KmerExactIndex requires at least one k-mer layer");
  }
  constexpr std::uint64_t header_size = 52;
  std::array<std::uint8_t, header_size> placeholder{};
  write_bytes(s.out, placeholder);
  s.header.metadata_offset = header_size;
  s.header.router_directory_offset = 0;
  write_le<std::uint64_t>(s.out, document_count);
  write_le<std::uint64_t>(s.out, layer_count);
  write_string(s.out, source_uri);
  write_string(s.out, source_checksum);
  write_string(s.out, build_command);
  write_le<std::uint64_t>(s.out, sequences.size());
  for (const auto& sequence : sequences) {
    write_le<std::uint32_t>(s.out, sequence.document_id);
    write_le<std::uint64_t>(s.out, sequence.sequence_id);
    write_le<std::uint64_t>(s.out, sequence.length);
    write_string(s.out, sequence.name);
  }
  s.header.dictionary_directory_offset = output_offset(s.out);
  s.layers_expected = layer_count;
  s.preamble_written = true;
}

void KmerIndexStreamWriter::begin_layer(std::uint16_t k, std::uint64_t document_count) {
  auto& s = *impl_;
  if (!s.preamble_written || s.in_layer || s.finished) {
    throw std::logic_error("AIMS index layer started out of order");
  }
  if (s.layers_written >= s.layers_expected) {
    throw std::logic_error("more AIMS index layers than declared");
  }
  const auto base = s.final_path.filename().string();
  s.metadata_path = temporary_index_path(s.staging_dir / (base + ".layer-metadata"));
  s.metadata_out.open(s.metadata_path, std::ios::binary | std::ios::trunc);
  s.region_path = temporary_index_path(s.staging_dir / (base + ".layer-postings"));
  s.region_out.open(s.region_path, std::ios::binary | std::ios::trunc);
  if (!s.metadata_out || !s.region_out) {
    throw std::runtime_error("failed to open AIMS staging files in: " + s.staging_dir.string());
  }

  write_le<std::uint16_t>(s.out, k);
  write_le<std::uint8_t>(s.out, static_cast<std::uint8_t>(SeedFamily::Kmer));
  write_le<std::uint8_t>(s.out, 0);
  write_le<std::uint64_t>(s.out, document_count);
  s.layer_seed_count_offset = output_offset(s.out);
  write_le<std::uint64_t>(s.out, 0); // seed count, patched in end_layer()
  s.layer_seed_count = 0;
  s.metadata_bytes = 0;
  s.region_bytes = 0;
  s.in_layer = true;
}

void KmerIndexStreamWriter::append_seed(EncodedSeed value,
                                        const index::SeedMetadata& metadata,
                                        std::span<const std::uint8_t> encoded_block) {
  auto& s = *impl_;
  if (!s.in_layer) {
    throw std::logic_error("AIMS seed appended outside a layer");
  }
  if (s.layer_seed_count != 0 && value <= s.last_value) {
    throw std::runtime_error("AIMS streamed seeds must be strictly increasing");
  }
  if (metadata.estimated_posting_bytes != encoded_block.size() ||
      metadata.document_frequency > metadata.collection_frequency) {
    throw std::runtime_error("invalid AIMS seed metadata");
  }
  for (unsigned b = 0; b < 8U; ++b) {
    s.key_buffer.push_back(static_cast<std::uint8_t>(value >> (8U * b)));
  }
  const auto metadata_before = s.metadata_buffer.size();
  append_varint(s.metadata_buffer, metadata.document_frequency);
  append_varint(s.metadata_buffer, metadata.collection_frequency);
  s.metadata_buffer.push_back(static_cast<std::uint8_t>(metadata.frequency_class));
  append_varint(s.metadata_buffer, encoded_block.size());
  s.metadata_bytes += s.metadata_buffer.size() - metadata_before;
  s.region_buffer.insert(s.region_buffer.end(), encoded_block.begin(), encoded_block.end());
  s.region_bytes += encoded_block.size();
  s.last_value = value;
  ++s.layer_seed_count;

  if (s.key_buffer.size() >= stream_buffer_flush_bytes) {
    flush_buffer(s.out, s.key_buffer);
  }
  if (s.metadata_buffer.size() >= stream_buffer_flush_bytes) {
    flush_buffer(s.metadata_out, s.metadata_buffer);
  }
  if (s.region_buffer.size() >= stream_buffer_flush_bytes) {
    flush_buffer(s.region_out, s.region_buffer);
  }
}

void KmerIndexStreamWriter::end_layer() {
  auto& s = *impl_;
  if (!s.in_layer) {
    throw std::logic_error("AIMS index layer ended without being started");
  }
  flush_buffer(s.out, s.key_buffer);
  flush_buffer(s.metadata_out, s.metadata_buffer);
  flush_buffer(s.region_out, s.region_buffer);
  s.metadata_out.close();
  s.region_out.close();
  if (!s.metadata_out || !s.region_out) {
    throw std::runtime_error("failed to finalize AIMS staging files");
  }

  const auto resume = output_offset(s.out);
  s.out.seekp(static_cast<std::streamoff>(s.layer_seed_count_offset));
  write_le<std::uint64_t>(s.out, s.layer_seed_count);
  s.out.seekp(static_cast<std::streamoff>(resume));

  ByteProgress copy_progress;
  const auto copy_total = s.metadata_bytes + s.region_bytes;
  if (s.progress) {
    copy_progress = [&s](std::uint64_t done, std::uint64_t total) {
      s.progress(Stage::AssembleLayer, done, total);
    };
    copy_progress(0, copy_total);
  }
  write_le<std::uint64_t>(s.out, s.metadata_bytes);
  append_file_contents(s.out, s.metadata_path, s.metadata_bytes, copy_progress, 0, copy_total);
  if (!s.posting_offset_set) {
    s.header.posting_directory_offset = output_offset(s.out);
    s.posting_offset_set = true;
  }
  write_le<std::uint64_t>(s.out, s.region_bytes);
  append_file_contents(s.out, s.region_path, s.region_bytes, copy_progress, s.metadata_bytes,
                       copy_total);
  if (copy_progress) {
    copy_progress(copy_total, copy_total);
  }
  s.remove_staging();
  s.in_layer = false;
  ++s.layers_written;
}

void KmerIndexStreamWriter::finish() {
  auto& s = *impl_;
  if (!s.preamble_written || s.in_layer || s.finished ||
      s.layers_written != s.layers_expected) {
    throw std::logic_error("AIMS index finished before all layers were written");
  }
  s.header.checksum_footer_offset = output_offset(s.out);
  s.out.seekp(0);
  write_header(s.out, s.header);
  s.out.flush();
  if (!s.out) {
    throw std::runtime_error("failed to finalize temporary AIMS index");
  }
  s.out.close();
  ByteProgress checksum_progress;
  if (s.progress) {
    checksum_progress = [&s](std::uint64_t done, std::uint64_t total) {
      s.progress(Stage::Checksum, done, total);
    };
  }
  install_index_with_checksum(s.temporary, s.final_path, checksum_progress);
  s.finished = true;
}

void KmerIndexStreamWriter::set_progress_callback(ProgressCallback callback) {
  impl_->progress = std::move(callback);
}

} // namespace aims::serialization
