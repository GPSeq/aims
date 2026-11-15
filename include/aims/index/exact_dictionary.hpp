#pragma once

#include <optional>
#include <span>
#include <vector>

#include "aims/types.hpp"

namespace aims::index {

struct SeedMetadata {
  std::uint64_t document_frequency{0};
  std::uint64_t collection_frequency{0};
  std::uint64_t estimated_posting_bytes{0};
  FrequencyClass frequency_class{FrequencyClass::Rare};
};

class ExactDictionary {
public:
  virtual ~ExactDictionary() = default;
  [[nodiscard]] virtual bool contains(const SeedKey& key) const = 0;
  [[nodiscard]] virtual std::optional<SeedId> id(const SeedKey& key) const = 0;
  [[nodiscard]] virtual const SeedMetadata& metadata(SeedId id) const = 0;
  [[nodiscard]] virtual std::uint64_t size() const noexcept = 0;
  /** Hint that id(key) will be called soon; lets batched lookups overlap memory latency. */
  virtual void prefetch(const SeedKey& key) const noexcept { static_cast<void>(key); }
};

class SortedArrayDictionary final : public ExactDictionary {
public:
  void build(std::vector<SeedKey> keys, std::vector<SeedMetadata> metadata);

  [[nodiscard]] bool contains(const SeedKey& key) const override;
  [[nodiscard]] std::optional<SeedId> id(const SeedKey& key) const override;
  [[nodiscard]] const SeedMetadata& metadata(SeedId id) const override;
  [[nodiscard]] std::uint64_t size() const noexcept override;
  void prefetch(const SeedKey& key) const noexcept override;
  [[nodiscard]] std::span<const SeedKey> keys() const noexcept;

private:
  std::vector<SeedKey> keys_{};
  std::vector<SeedMetadata> metadata_{};
  // Open-addressing slots contain indexes into keys_; max SeedId marks an empty slot.
  // Open-addressing slot: the high 32 hash bits act as a tag so that probes past non-matching
  // entries never dereference keys_. Empty slots carry id == empty_slot_id.
  struct IdSlot {
    std::uint32_t tag{0};
    std::uint32_t id{0};
  };
  static constexpr std::uint32_t empty_slot_id = 0xffffffffU;

  std::vector<IdSlot> id_slots_{};
  std::size_t id_slot_mask_{0};
};

} // namespace aims::index
