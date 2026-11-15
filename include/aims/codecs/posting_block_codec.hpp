#pragma once

#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "aims/index/posting.hpp"

namespace aims::codecs {

namespace detail {

[[noreturn]] void throw_posting_block_error(const char* message);

// Bounds-checked LEB128 reader shared by the posting block decoder.
inline std::uint64_t read_posting_varint(const std::uint8_t* data,
                                         std::size_t size,
                                         std::size_t& offset) {
  // Fast path: most posting fields fit in one byte.
  if (offset < size && data[offset] < 0x80U) {
    return data[offset++];
  }
  std::uint64_t value = 0;
  std::uint32_t shift = 0;
  while (offset < size) {
    const auto byte = data[offset++];
    if (shift == 63U && (byte & 0x7eU) != 0) {
      throw_posting_block_error("posting block varint exceeds uint64 range");
    }
    value |= static_cast<std::uint64_t>(byte & 0x7fU) << shift;
    if ((byte & 0x80U) == 0) {
      return value;
    }
    shift += 7U;
    if (shift >= 64U) {
      throw_posting_block_error("invalid posting block varint");
    }
  }
  throw_posting_block_error("truncated posting block");
}

} // namespace detail

/**
 * Posting block codec.
 *
 * Each posting is stored as three LEB128 varints:
 *   1. document ID: absolute for the first posting, otherwise a delta from the previous posting.
 *   2. sequence ID: a delta when the document repeats, otherwise zigzag(sequence_id - document_id)
 *      so the common one-sequence-per-document layout costs a single byte.
 *   3. (position_part << 1) | strand, where position_part is a delta when the sequence repeats
 *      and the absolute position otherwise.
 */
class PostingBlockCodec {
public:
  [[nodiscard]] std::vector<std::uint8_t>
  encode(std::span<const index::Posting> postings) const;

  /** Append the encoding of `postings` to `out` without allocating an intermediate buffer. */
  void encode_append(std::span<const index::Posting> postings,
                     std::vector<std::uint8_t>& out) const;

  [[nodiscard]] std::vector<index::Posting>
  decode(std::span<const std::uint8_t> bytes, std::uint64_t expected_count) const;

  template <typename Visitor>
  void visit(std::span<const std::uint8_t> bytes,
             std::uint64_t expected_count,
             Visitor&& visitor) const {
    const auto* data = bytes.data();
    const auto size = bytes.size();
    std::size_t offset = 0;
    DocumentId previous_doc = 0;
    SequenceId previous_seq = 0;
    Position previous_pos = 0;

    for (std::uint64_t i = 0; i < expected_count; ++i) {
      const auto doc_field = detail::read_posting_varint(data, size, offset);
      const auto seq_field = detail::read_posting_varint(data, size, offset);
      const auto pos_field = detail::read_posting_varint(data, size, offset);

      if ((i == 0 && doc_field > std::numeric_limits<DocumentId>::max()) ||
          (i != 0 && doc_field > std::numeric_limits<DocumentId>::max() - previous_doc)) {
        detail::throw_posting_block_error("posting block document ID overflow");
      }
      const auto document_id = i == 0 ? static_cast<DocumentId>(doc_field)
                                      : static_cast<DocumentId>(previous_doc + doc_field);
      const bool same_document = i != 0 && doc_field == 0;

      SequenceId sequence_id = 0;
      if (same_document) {
        if (seq_field > std::numeric_limits<SequenceId>::max() - previous_seq) {
          detail::throw_posting_block_error("posting block sequence ID overflow");
        }
        sequence_id = previous_seq + seq_field;
      } else {
        // Zigzag-decoded signed offset from the document ID, applied modulo 2^64.
        const auto offset_from_doc = (seq_field >> 1U) ^ (~(seq_field & 1U) + 1U);
        sequence_id = static_cast<SequenceId>(document_id) + offset_from_doc;
      }

      const bool same_sequence = same_document && sequence_id == previous_seq;
      const auto position_part = pos_field >> 1U;
      if (same_sequence && position_part > std::numeric_limits<Position>::max() - previous_pos) {
        detail::throw_posting_block_error("posting block position overflow");
      }
      const auto position = same_sequence ? previous_pos + position_part : position_part;

      visitor(index::Posting{
          .document_id = document_id,
          .sequence_id = sequence_id,
          .position = position,
          .strand = static_cast<Strand>(pos_field & 1U),
      });
      previous_doc = document_id;
      previous_seq = sequence_id;
      previous_pos = position;
    }

    if (offset != size) {
      detail::throw_posting_block_error("trailing bytes in posting block");
    }
  }
};

} // namespace aims::codecs
