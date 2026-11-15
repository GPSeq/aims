#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "aims/index/exact_dictionary.hpp"
#include "aims/seeds/seed_generator.hpp"

namespace aims::query {

struct PlannedSeed {
  SeedOccurrence occurrence{};
  // Resolved once during planning; absent seeds leave this empty and carry a skip reason.
  std::optional<SeedId> seed_id;
  double information{0.0};
  double estimated_cost{1.0};
  double priority{0.0};
  // Empty when the seed is usable. Always points at a static string, so no allocation per seed.
  std::string_view skip_reason;
};

struct QueryPlan {
  SeedFamily family{SeedFamily::Kmer};
  std::uint16_t k{0};
  std::vector<PlannedSeed> seeds;
  std::uint64_t seeds_generated{0};
  std::string label;
};

class QueryPlanner {
public:
  [[nodiscard]] QueryPlan plan(
      std::vector<SeedOccurrence> generated,
      const index::ExactDictionary& dictionary,
      std::uint64_t document_count) const;
};

} // namespace aims::query
