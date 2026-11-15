#include "aims/seeds/kmer_generator.hpp"

#include <cassert>
#include <limits>

#include "aims/seeds/dna.hpp"

namespace aims::seeds {
std::vector<SeedOccurrence>
KmerGenerator::generate(SequenceView sequence, const SeedGenerationParams& params) const {
  // The two-bit representation fits k <= 32 inside a uint64_t.
  assert(params.k <= 32);
  // Store all generated occurrences for this sequence.
  std::vector<SeedOccurrence> out;
  // Reject invalid k values early.
  if (params.k == 0 || !can_encode_k(params.k)) {
    return out;
  }
  out.reserve(sequence.bases.size() >= params.k ? sequence.bases.size() - params.k + 1U : 0U);
  visit_kmers(sequence.bases, params.k, params.canonical,
              [&](EncodedSeed value, Position position, Strand strand) {
                out.push_back(SeedOccurrence{
                    .key = SeedKey{.value = value, .family = params.family, .k = params.k},
                    .document_id = sequence.document_id,
                    .sequence_id = sequence.sequence_id,
                    .position = position,
                    .strand = strand,
                });
              });
  // Return all exact seed occurrences for this sequence.
  return out;
}

std::optional<std::uint8_t> encode_base(char base) noexcept {
  // Map uppercase and lowercase DNA bases into two-bit values.
  switch (base) {
  case 'A':
  case 'a':
    return 0U;
  case 'C':
  case 'c':
    return 1U;
  case 'G':
  case 'g':
    return 2U;
  case 'T':
  case 't':
    return 3U;
  default:
    // Ambiguous or non-DNA characters are deliberately not encoded.
    return std::nullopt;
  }
}

char decode_base(std::uint8_t bits) noexcept {
  // Lookup table for the inverse two-bit base encoding.
  static constexpr char table[] = {'A', 'C', 'G', 'T'};
  // Masking keeps the function total for any uint8_t input.
  return table[bits & 0x3U];
}

std::uint8_t complement_bits(std::uint8_t bits) noexcept {
  // With A=0,C=1,G=2,T=3, bitwise inversion over two bits gives the complement.
  return static_cast<std::uint8_t>((~static_cast<unsigned>(bits)) & 0x3U);
}

char complement_base(char base) noexcept {
  // Encode first so lowercase and uppercase share one complement implementation.
  const auto bits = encode_base(base);
  // Unknown bases are represented as N in reverse-complement strings.
  return bits.has_value() ? decode_base(complement_bits(*bits)) : 'N';
}

std::string reverse_complement(std::string_view sequence) {
  // Allocate the final reverse-complement string once.
  std::string out;
  // Preserve length exactly.
  out.reserve(sequence.size());
  // Read bases in reverse order and complement each one.
  for (auto it = sequence.rbegin(); it != sequence.rend(); ++it) {
    out.push_back(complement_base(*it));
  }
  // Return the reverse-complement sequence.
  return out;
}

bool can_encode_k(std::uint16_t k) noexcept {
  // A uint64_t stores at most 32 two-bit bases.
  return k > 0 && k <= 32;
}

EncodedSeed forward_kmer(std::string_view kmer) {
  // Reject k values that cannot fit the selected integer representation.
  if (!can_encode_k(static_cast<std::uint16_t>(kmer.size()))) {
    return invalid_seed;
  }
  // Build the two-bit integer from left to right.
  EncodedSeed value = 0;
  // Encode every base.
  for (const char base : kmer) {
    // Convert A/C/G/T into two bits.
    const auto bits = encode_base(base);
    // Any ambiguous base invalidates the whole seed.
    if (!bits.has_value()) {
      return invalid_seed;
    }
    // Shift the previous bases and append the current base bits.
    value = (value << 2U) | static_cast<EncodedSeed>(*bits);
  }
  // Return the forward-strand encoding.
  return value;
}

EncodedSeed reverse_complement_kmer(std::string_view kmer) {
  // Reject k values that cannot fit the selected integer representation.
  if (!can_encode_k(static_cast<std::uint16_t>(kmer.size()))) {
    return invalid_seed;
  }
  // Build the reverse-complement two-bit integer from right to left.
  EncodedSeed value = 0;
  // Visit the input in reverse order.
  for (auto it = kmer.rbegin(); it != kmer.rend(); ++it) {
    // Convert the original base into two bits.
    const auto bits = encode_base(*it);
    // Any ambiguous base invalidates the whole seed.
    if (!bits.has_value()) {
      return invalid_seed;
    }
    // Append the complemented base bits.
    value = (value << 2U) | static_cast<EncodedSeed>(complement_bits(*bits));
  }
  // Return the reverse-complement encoding.
  return value;
}

CanonicalSeed canonical_kmer(std::string_view kmer) {
  // Encode the k-mer as written.
  const EncodedSeed fwd = forward_kmer(kmer);
  // Encode the reverse-complement k-mer.
  const EncodedSeed rev = reverse_complement_kmer(kmer);
  // If either representation failed, the canonical seed is invalid.
  if (fwd == invalid_seed || rev == invalid_seed) {
    return {};
  }
  // Choose the smaller integer so both DNA strands map to the same seed key.
  if (rev < fwd) {
    return CanonicalSeed{.value = rev, .strand = Strand::Reverse};
  }
  // Forward is used on ties, including palindromic k-mers.
  return CanonicalSeed{.value = fwd, .strand = Strand::Forward};
}

} // namespace aims::seeds
