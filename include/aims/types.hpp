#pragma once

#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <functional>

namespace aims {

using DocumentId = std::uint32_t;
using SequenceId = std::uint64_t;
using Position = std::uint64_t;
using SeedId = std::uint64_t;
using EncodedSeed = std::uint64_t;

enum class Strand : std::uint8_t {
  Forward = 0,
  Reverse = 1,
};

enum class SeedFamily : std::uint8_t {
  Kmer = 0,
  // Reserved for format compatibility; the current implementation builds k-mer indexes only.
  Syncmer = 1,
  // Reserved for format compatibility; the current implementation builds k-mer indexes only.
  Strobemer = 2,
};

enum class FrequencyClass : std::uint8_t {
  Rare = 0,
  Medium = 1,
  Hot = 2,
  VeryHot = 3,
};

struct SequenceView {
  std::string_view bases;
  DocumentId document_id{0};
  SequenceId sequence_id{0};
  std::string_view name;
};

struct SeedKey {
  EncodedSeed value{0};
  SeedFamily family{SeedFamily::Kmer};
  std::uint16_t k{0};

  friend auto operator<=>(const SeedKey&, const SeedKey&) = default;
};

struct SeedOccurrence {
  SeedKey key{};
  DocumentId document_id{0};
  SequenceId sequence_id{0};
  Position position{0};
  Strand strand{Strand::Forward};
};

constexpr EncodedSeed invalid_seed = std::numeric_limits<EncodedSeed>::max();

} // namespace aims

namespace aims {

// Full-avalanche 64-bit finalizer (MurmurHash3 fmix64). Canonical k-mer values are highly
// structured, and libstdc++ hashes integers with the identity function, so open-addressing
// tables keyed directly by k-mers cluster badly without an explicit mixer.
[[nodiscard]] constexpr std::uint64_t mix64(std::uint64_t value) noexcept {
  value ^= value >> 33U;
  value *= 0xff51afd7ed558ccdULL;
  value ^= value >> 33U;
  value *= 0xc4ceb9fe1a85ec53ULL;
  value ^= value >> 33U;
  return value;
}

} // namespace aims

template <>
struct std::hash<aims::SeedKey> {
  [[nodiscard]] std::size_t operator()(const aims::SeedKey& key) const noexcept {
    // family and k occupy otherwise-unused tweak bits before the value is mixed.
    const auto tweak = (static_cast<std::uint64_t>(key.k) << 8U) |
                       static_cast<std::uint64_t>(key.family);
    return static_cast<std::size_t>(
        aims::mix64(key.value ^ aims::mix64(tweak + 0x9e3779b97f4a7c15ULL)));
  }
};
