#include "aims/query/candidate_accumulator.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace aims::query {

CandidateAccumulator::CandidateAccumulator(CandidateAccumulatorOptions options)
    : options_(options) {}

namespace {

bool candidate_ranks_before(const CandidateScore& lhs, const CandidateScore& rhs) {
  if (lhs.score != rhs.score) {
    return lhs.score > rhs.score;
  }
  if (lhs.supporting_seeds != rhs.supporting_seeds) {
    return lhs.supporting_seeds > rhs.supporting_seeds;
  }
  return lhs < rhs;
}

constexpr std::size_t initial_slots = 64;

std::uint64_t diagonal_hash(std::uint32_t candidate, std::uint64_t diagonal) noexcept {
  return mix64(diagonal ^ (static_cast<std::uint64_t>(candidate) * 0x9e3779b97f4a7c15ULL));
}

} // namespace

std::uint64_t CandidateAccumulator::candidate_hash(DocumentId document_id,
                                                   SequenceId sequence_id,
                                                   Strand strand) noexcept {
  const auto doc_strand = (static_cast<std::uint64_t>(document_id) << 1U) |
                          static_cast<std::uint64_t>(strand);
  return mix64(sequence_id ^ mix64(doc_strand + 0x9e3779b97f4a7c15ULL));
}

void CandidateAccumulator::grow_candidate_slots() {
  const auto slot_count = candidate_slots_.empty() ? initial_slots : candidate_slots_.size() * 2U;
  candidate_slots_.assign(slot_count, empty_slot);
  const auto mask = slot_count - 1U;
  for (std::size_t i = 0; i < entries_.size(); ++i) {
    const auto& score = entries_[i].score;
    auto slot = static_cast<std::size_t>(
                    candidate_hash(score.document_id, score.sequence_id, score.strand)) &
                mask;
    while (candidate_slots_[slot] != empty_slot) {
      slot = (slot + 1U) & mask;
    }
    candidate_slots_[slot] = static_cast<std::uint32_t>(i);
  }
}

void CandidateAccumulator::grow_diagonal_slots() {
  const auto slot_count = diagonal_slots_.empty() ? initial_slots : diagonal_slots_.size() * 2U;
  std::vector<DiagonalSlot> old(slot_count);
  old.swap(diagonal_slots_);
  const auto mask = slot_count - 1U;
  for (const auto& bin : old) {
    if (bin.candidate == empty_slot) {
      continue;
    }
    auto slot = static_cast<std::size_t>(diagonal_hash(bin.candidate, bin.diagonal)) & mask;
    while (diagonal_slots_[slot].candidate != empty_slot) {
      slot = (slot + 1U) & mask;
    }
    diagonal_slots_[slot] = bin;
  }
}

std::uint32_t CandidateAccumulator::find_or_create_candidate(const index::Posting& posting,
                                                             bool& created) {
  created = false;
  if (candidate_slots_.empty()) {
    grow_candidate_slots();
  }
  const auto mask = candidate_slots_.size() - 1U;
  auto slot = static_cast<std::size_t>(
                  candidate_hash(posting.document_id, posting.sequence_id, posting.strand)) &
              mask;
  while (true) {
    const auto index = candidate_slots_[slot];
    if (index == empty_slot) {
      break;
    }
    const auto& score = entries_[index].score;
    if (score.document_id == posting.document_id && score.sequence_id == posting.sequence_id &&
        score.strand == posting.strand) {
      return index;
    }
    slot = (slot + 1U) & mask;
  }

  if (options_.max_candidates != 0 && entries_.size() >= options_.max_candidates) {
    return empty_slot;
  }
  if (entries_.size() >= empty_slot - 1U) {
    throw std::length_error("too many candidates for one query");
  }
  const auto index = static_cast<std::uint32_t>(entries_.size());
  entries_.push_back(CandidateEntry{
      .score = CandidateScore{
          .document_id = posting.document_id,
          .sequence_id = posting.sequence_id,
          .strand = posting.strand,
      },
  });
  candidate_slots_[slot] = index;
  created = true;
  // Keep the load factor at or below one half.
  if (entries_.size() * 2U > candidate_slots_.size()) {
    grow_candidate_slots();
  }
  return index;
}

CandidateAccumulator::DiagonalSlot& CandidateAccumulator::diagonal_bin(std::uint32_t candidate,
                                                                      std::uint64_t diagonal) {
  if ((diagonal_count_ + 1U) * 2U > diagonal_slots_.size()) {
    grow_diagonal_slots();
  }
  const auto mask = diagonal_slots_.size() - 1U;
  auto slot = static_cast<std::size_t>(diagonal_hash(candidate, diagonal)) & mask;
  while (true) {
    auto& bin = diagonal_slots_[slot];
    if (bin.candidate == empty_slot) {
      bin.candidate = candidate;
      bin.diagonal = diagonal;
      ++diagonal_count_;
      return bin;
    }
    if (bin.candidate == candidate && bin.diagonal == diagonal) {
      return bin;
    }
    slot = (slot + 1U) & mask;
  }
}

void CandidateAccumulator::add_postings(index::PostingView postings,
                                        double seed_weight,
                                        instrumentation::QueryMetrics& metrics) {
  metrics.postings_decoded += postings.size();
  metrics.exact_bytes_read += postings.bytes();

  for (const auto& posting : postings) {
    add_posting(posting, seed_weight, metrics);
  }
  metrics.peak_accumulator_bytes =
      std::max(metrics.peak_accumulator_bytes, estimated_bytes());
}

void CandidateAccumulator::add_posting(const index::Posting& posting,
                                       double seed_weight,
                                       instrumentation::QueryMetrics& metrics,
                                       std::uint32_t support_increment) {
  bool created = false;
  const auto index = find_or_create_candidate(posting, created);
  ++metrics.candidates_touched;
  if (index == empty_slot) {
    return;
  }
  auto& entry = entries_[index];
  if (created) {
    ++metrics.candidates_created;
    entry.score.supporting_seeds = support_increment;
    entry.score.score = seed_weight;
    entry.base_support = support_increment;
    entry.base_score = seed_weight;
    metrics.peak_accumulator_bytes =
        std::max(metrics.peak_accumulator_bytes, estimated_bytes());
    return;
  }
  entry.base_support += support_increment;
  entry.base_score += seed_weight;
  entry.score.supporting_seeds = entry.base_support + entry.best_diagonal_support;
  entry.score.score = entry.base_score + entry.best_diagonal_score;
}

void CandidateAccumulator::add_positional_posting(const index::Posting& posting,
                                                  Position query_position,
                                                  std::uint16_t k,
                                                  double seed_weight,
                                                  instrumentation::QueryMetrics& metrics) {
  bool created = false;
  const auto index = find_or_create_candidate(posting, created);
  ++metrics.candidates_touched;
  if (index == empty_slot) {
    return;
  }
  if (created) {
    ++metrics.candidates_created;
  }

  // Forward matches preserve coordinate direction. Reverse matches use ref + query + k so the
  // same reverse-complement placement has one k-independent diagonal across multiple layers.
  const auto diagonal = posting.strand == Strand::Forward
                            ? posting.position - query_position
                            : posting.position + query_position + static_cast<Position>(k);
  const auto bins_before = diagonal_slots_.size();
  auto& bin = diagonal_bin(index, diagonal);
  ++bin.supporting_seeds;
  bin.score += seed_weight;
  auto& entry = entries_[index];
  if (bin.score > entry.best_diagonal_score ||
      (bin.score == entry.best_diagonal_score &&
       bin.supporting_seeds > entry.best_diagonal_support)) {
    entry.best_diagonal_score = bin.score;
    entry.best_diagonal_support = bin.supporting_seeds;
    entry.score.score = entry.base_score + bin.score;
    entry.score.supporting_seeds = entry.base_support + bin.supporting_seeds;
  }
  // Memory only changes when a candidate or table is added; skip the bookkeeping otherwise.
  if (created || bins_before != diagonal_slots_.size()) {
    metrics.peak_accumulator_bytes =
        std::max(metrics.peak_accumulator_bytes, estimated_bytes());
  }
}

std::vector<CandidateScore> CandidateAccumulator::top_k(std::uint32_t k) const {
  if (k == 0 || entries_.empty()) {
    return {};
  }
  std::vector<CandidateScore> out;
  out.reserve(entries_.size());
  for (const auto& entry : entries_) {
    out.push_back(entry.score);
  }
  const auto result_size = std::min<std::size_t>(out.size(), k);
  std::partial_sort(out.begin(), out.begin() + static_cast<std::ptrdiff_t>(result_size), out.end(),
                    candidate_ranks_before);
  out.resize(result_size);
  return out;
}

std::uint64_t CandidateAccumulator::tie_aware_rank(DocumentId document_id) const noexcept {
  const CandidateScore* best = nullptr;
  for (const auto& entry : entries_) {
    if (entry.score.document_id == document_id &&
        (best == nullptr || entry.score.score > best->score ||
         (entry.score.score == best->score &&
          entry.score.supporting_seeds > best->supporting_seeds))) {
      best = &entry.score;
    }
  }
  if (best == nullptr) {
    return 0;
  }
  std::uint64_t better = 0;
  for (const auto& entry : entries_) {
    if (entry.score.score > best->score ||
        (entry.score.score == best->score &&
         entry.score.supporting_seeds > best->supporting_seeds)) {
      ++better;
    }
  }
  return better + 1U;
}

std::uint64_t CandidateAccumulator::candidate_count() const noexcept {
  return entries_.size();
}

std::uint64_t CandidateAccumulator::estimated_bytes() const noexcept {
  return entries_.capacity() * sizeof(CandidateEntry) +
         candidate_slots_.size() * sizeof(std::uint32_t) +
         diagonal_slots_.size() * sizeof(DiagonalSlot);
}

} // namespace aims::query
