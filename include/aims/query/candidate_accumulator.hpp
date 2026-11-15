#pragma once

#include <cstdint>
#include <vector>

#include "aims/index/postings.hpp"
#include "aims/instrumentation/metrics.hpp"

namespace aims::query {

struct CandidateScore {
  DocumentId document_id{0};
  SequenceId sequence_id{0};
  Strand strand{Strand::Forward};
  std::uint32_t supporting_seeds{0};
  double score{0.0};

  friend auto operator<=>(const CandidateScore&, const CandidateScore&) = default;
};

struct CandidateAccumulatorOptions {
  std::uint64_t max_candidates{0};
};

class CandidateAccumulator {
public:
  explicit CandidateAccumulator(CandidateAccumulatorOptions options = {});

  /**
   * @fn add_posting
   * @brief Add one decoded posting to the candidate accumulator.
   * @signature void add_posting(const index::Posting& posting, double seed_weight, instrumentation::QueryMetrics& metrics, std::uint32_t support_increment);
   * @param posting Decoded exact seed occurrence.
   * @param seed_weight Information-derived weight for the queried seed.
   * @param metrics Query metrics updated with candidate counts and memory estimates.
   * @param support_increment Number of deduplicated query occurrences represented by this posting.
   * @throws None.
   * @return None.
   */
  void add_posting(const index::Posting& posting,
                   double seed_weight,
                   instrumentation::QueryMetrics& metrics,
                   std::uint32_t support_increment = 1);

  /**
   * Add coordinate-aware evidence. Only the strongest exact coordinate diagonal contributes to
   * each candidate, preventing repetitive Cartesian seed matches from inflating its rank.
   */
  void add_positional_posting(const index::Posting& posting,
                              Position query_position,
                              std::uint16_t k,
                              double seed_weight,
                              instrumentation::QueryMetrics& metrics);

  void add_postings(index::PostingView postings,
                   double seed_weight,
                   instrumentation::QueryMetrics& metrics);

  /**
   * @fn top_k
   * @brief Return the highest-scoring candidate records.
   * @signature std::vector<CandidateScore> top_k(std::uint32_t k) const;
   * @param k Maximum number of candidates to return.
   * @throws None.
   * @return Candidate records sorted by score, supporting seeds, and stable identifiers.
   */
  [[nodiscard]] std::vector<CandidateScore> top_k(std::uint32_t k) const;
  /**
   * Tie-aware rank of a document: 1 + the number of candidates strictly better than the
   * document's best candidate on (score, supporting seeds), or 0 if it is not a candidate.
   */
  [[nodiscard]] std::uint64_t tie_aware_rank(DocumentId document_id) const noexcept;
  [[nodiscard]] std::uint64_t candidate_count() const noexcept;
  [[nodiscard]] std::uint64_t estimated_bytes() const noexcept;

private:
  struct CandidateEntry {
    CandidateScore score{};
    std::uint32_t base_support{0};
    double base_score{0.0};
    std::uint32_t best_diagonal_support{0};
    double best_diagonal_score{0.0};
  };

  // Flat open-addressing tables. Candidates live densely in entries_; candidate_slots_ maps a
  // hashed (document, sequence, strand) key to an entries_ index. Diagonal bins are keyed by
  // (entries_ index, diagonal), which is smaller and cheaper to hash than the full key.
  static constexpr std::uint32_t empty_slot = 0xffffffffU;

  struct DiagonalSlot {
    std::uint64_t diagonal{0};
    double score{0.0};
    std::uint32_t candidate{empty_slot};
    std::uint32_t supporting_seeds{0};
  };

  [[nodiscard]] static std::uint64_t candidate_hash(DocumentId document_id,
                                                    SequenceId sequence_id,
                                                    Strand strand) noexcept;
  // Returns the entries_ index for the posting's candidate, creating it when allowed, or
  // empty_slot when the candidate budget refuses a new candidate.
  [[nodiscard]] std::uint32_t find_or_create_candidate(const index::Posting& posting,
                                                       bool& created);
  void grow_candidate_slots();
  void grow_diagonal_slots();
  [[nodiscard]] DiagonalSlot& diagonal_bin(std::uint32_t candidate, std::uint64_t diagonal);

  CandidateAccumulatorOptions options_{};
  std::vector<CandidateEntry> entries_{};
  std::vector<std::uint32_t> candidate_slots_{};
  std::vector<DiagonalSlot> diagonal_slots_{};
  std::size_t diagonal_count_{0};
};

} // namespace aims::query
