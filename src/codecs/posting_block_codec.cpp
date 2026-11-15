#include "aims/codecs/posting_block_codec.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace aims::codecs {
namespace detail {

void throw_posting_block_error(const char* message) {
  throw std::runtime_error(message);
}

} // namespace detail

namespace {

void append_varint(std::vector<std::uint8_t>& out, std::uint64_t value) {
  while (value >= 0x80U) {
    out.push_back(static_cast<std::uint8_t>((value & 0x7fU) | 0x80U));
    value >>= 7U;
  }
  out.push_back(static_cast<std::uint8_t>(value));
}

std::uint64_t zigzag_offset(std::uint64_t value, std::uint64_t base) noexcept {
  // Two's-complement difference interpreted as signed, then zigzag-encoded.
  const auto difference = value - base;
  const auto sign = static_cast<std::uint64_t>(0) - (difference >> 63U);
  return (difference << 1U) ^ sign;
}

} // namespace

std::vector<std::uint8_t>
PostingBlockCodec::encode(std::span<const index::Posting> postings) const {
  std::vector<std::uint8_t> out;
  out.reserve(postings.size() * 4U);
  encode_append(postings, out);
  return out;
}

void PostingBlockCodec::encode_append(std::span<const index::Posting> postings,
                                      std::vector<std::uint8_t>& out) const {
  DocumentId previous_doc = 0;
  SequenceId previous_seq = 0;
  Position previous_pos = 0;
  bool first = true;

  for (const auto& posting : postings) {
    if (!first && posting.document_id < previous_doc) {
      throw std::invalid_argument("posting block must be sorted by document");
    }
    const bool same_doc = !first && posting.document_id == previous_doc;
    if (same_doc && posting.sequence_id < previous_seq) {
      throw std::invalid_argument("posting block must be sorted by sequence within document");
    }
    const bool same_seq = same_doc && posting.sequence_id == previous_seq;
    if (same_seq && posting.position < previous_pos) {
      throw std::invalid_argument("posting block must be sorted by position within sequence");
    }
    const auto position_part = same_seq ? posting.position - previous_pos : posting.position;
    if (position_part > (std::numeric_limits<Position>::max() >> 1U)) {
      throw std::invalid_argument("posting position exceeds the codec's 63-bit range");
    }

    append_varint(out, first ? posting.document_id : posting.document_id - previous_doc);
    append_varint(out, same_doc ? posting.sequence_id - previous_seq
                                : zigzag_offset(posting.sequence_id, posting.document_id));
    append_varint(out, (position_part << 1U) | static_cast<std::uint64_t>(posting.strand));

    previous_doc = posting.document_id;
    previous_seq = posting.sequence_id;
    previous_pos = posting.position;
    first = false;
  }
}

std::vector<index::Posting>
PostingBlockCodec::decode(std::span<const std::uint8_t> bytes,
                          std::uint64_t expected_count) const {
  std::vector<index::Posting> postings;
  // Every posting needs at least three bytes, which bounds hostile expected counts.
  postings.reserve(static_cast<std::size_t>(
      std::min<std::uint64_t>(expected_count, bytes.size() / 3U)));
  visit(bytes, expected_count, [&](const index::Posting& posting) {
    postings.push_back(posting);
  });
  return postings;
}

} // namespace aims::codecs
