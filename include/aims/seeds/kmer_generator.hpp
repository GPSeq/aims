#pragma once

#include <array>
#include <cstdint>
#include <limits>
#include <string_view>

#include "aims/seeds/seed_generator.hpp"

namespace aims::seeds {

namespace detail {

// 0..3 for A/C/G/T in either case, 4 for every other byte.
inline constexpr std::array<std::uint8_t, 256> base_code_table = [] {
  std::array<std::uint8_t, 256> table{};
  table.fill(4U);
  table['A'] = table['a'] = 0U;
  table['C'] = table['c'] = 1U;
  table['G'] = table['g'] = 2U;
  table['T'] = table['t'] = 3U;
  return table;
}();

} // namespace detail

/**
 * Visit every valid k-mer of `bases` without allocating.
 *
 * Ambiguous bases split extraction. For each window ending at base i the visitor receives
 * (encoded value, start position, strand): the canonical value (smaller of forward and
 * reverse-complement, forward on ties) when `canonical` is true, otherwise the forward value.
 * Requires 1 <= k <= 32.
 */
template <typename Visitor>
void visit_kmers(std::string_view bases, std::uint16_t k, bool canonical, Visitor&& visitor) {
  const auto shift = static_cast<unsigned>(2U * (k - 1U));
  const EncodedSeed mask = k == 32 ? std::numeric_limits<EncodedSeed>::max()
                                   : ((EncodedSeed{1} << static_cast<unsigned>(2U * k)) - 1U);
  EncodedSeed forward = 0;
  EncodedSeed reverse = 0;
  std::size_t valid_bases = 0;
  for (std::size_t i = 0; i < bases.size(); ++i) {
    const auto bits = detail::base_code_table[static_cast<unsigned char>(bases[i])];
    if (bits > 3U) {
      forward = 0;
      reverse = 0;
      valid_bases = 0;
      continue;
    }
    forward = ((forward << 2U) | static_cast<EncodedSeed>(bits)) & mask;
    reverse = (reverse >> 2U) | (static_cast<EncodedSeed>(3U - bits) << shift);
    if (++valid_bases < k) {
      continue;
    }
    const auto position = static_cast<Position>(i + 1U - k);
    if (canonical && reverse < forward) {
      visitor(reverse, position, Strand::Reverse);
    } else {
      visitor(forward, position, Strand::Forward);
    }
  }
}

class KmerGenerator final : public SeedGenerator {
public:
  [[nodiscard]] std::vector<SeedOccurrence>
  generate(SequenceView sequence, const SeedGenerationParams& params) const override;
};

} // namespace aims::seeds
