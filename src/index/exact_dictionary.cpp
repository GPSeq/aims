#include "aims/index/exact_dictionary.hpp"

#include <algorithm>
#include <cassert>
#include <limits>
#include <stdexcept>

namespace aims::index {

void SortedArrayDictionary::build(std::vector<SeedKey> keys, std::vector<SeedMetadata> metadata) {
  if (keys.size() != metadata.size()) {
    throw std::invalid_argument("dictionary keys and metadata must have equal length");
  }

  if (std::is_sorted(keys.begin(), keys.end())) {
    keys_ = std::move(keys);
    metadata_ = std::move(metadata);
  } else {
    std::vector<std::size_t> order(keys.size());
    for (std::size_t i = 0; i < order.size(); ++i) {
      order[i] = i;
    }
    std::sort(order.begin(), order.end(), [&](std::size_t lhs, std::size_t rhs) {
      return keys[lhs] < keys[rhs];
    });

    std::vector<SeedKey> sorted_keys;
    std::vector<SeedMetadata> sorted_metadata;
    sorted_keys.reserve(keys.size());
    sorted_metadata.reserve(metadata.size());
    for (const std::size_t idx : order) {
      sorted_keys.push_back(keys[idx]);
      sorted_metadata.push_back(metadata[idx]);
    }
    keys_ = std::move(sorted_keys);
    metadata_ = std::move(sorted_metadata);
  }
  if (std::adjacent_find(keys_.begin(), keys_.end()) != keys_.end()) {
    throw std::invalid_argument("dictionary keys must be unique");
  }
  id_slots_.clear();
  id_slot_mask_ = 0;
  if (keys_.empty()) {
    return;
  }
  if (keys_.size() >= empty_slot_id) {
    throw std::length_error("dictionary has too many keys for 32-bit lookup slots");
  }
  // Load factor <= 0.5 keeps linear-probe sequences short with a well-mixed hash.
  const auto required_slots = keys_.size() * 2U;
  std::size_t slot_count = 1;
  while (slot_count < required_slots) {
    slot_count *= 2U;
  }
  id_slots_.assign(slot_count, IdSlot{.tag = 0, .id = empty_slot_id});
  id_slot_mask_ = slot_count - 1U;
  for (std::size_t i = 0; i < keys_.size(); ++i) {
    const auto hash = static_cast<std::uint64_t>(std::hash<SeedKey>{}(keys_[i]));
    auto slot = static_cast<std::size_t>(hash) & id_slot_mask_;
    while (id_slots_[slot].id != empty_slot_id) {
      slot = (slot + 1U) & id_slot_mask_;
    }
    id_slots_[slot] = IdSlot{.tag = static_cast<std::uint32_t>(hash >> 32U),
                             .id = static_cast<std::uint32_t>(i)};
  }
}

bool SortedArrayDictionary::contains(const SeedKey& key) const {
  return id(key).has_value();
}

std::optional<SeedId> SortedArrayDictionary::id(const SeedKey& key) const {
  if (id_slots_.empty()) {
    return std::nullopt;
  }
  const auto hash = static_cast<std::uint64_t>(std::hash<SeedKey>{}(key));
  const auto tag = static_cast<std::uint32_t>(hash >> 32U);
  auto slot = static_cast<std::size_t>(hash) & id_slot_mask_;
  while (true) {
    const auto entry = id_slots_[slot];
    if (entry.id == empty_slot_id) {
      return std::nullopt;
    }
    if (entry.tag == tag && keys_[entry.id] == key) {
      return static_cast<SeedId>(entry.id);
    }
    slot = (slot + 1U) & id_slot_mask_;
  }
}

void SortedArrayDictionary::prefetch(const SeedKey& key) const noexcept {
  if (id_slots_.empty()) {
    return;
  }
  const auto slot = std::hash<SeedKey>{}(key) & id_slot_mask_;
#if defined(__GNUC__) || defined(__clang__)
  __builtin_prefetch(&id_slots_[slot]);
#else
  static_cast<void>(slot);
#endif
}

const SeedMetadata& SortedArrayDictionary::metadata(SeedId id) const {
  assert(id < metadata_.size());
  return metadata_.at(static_cast<std::size_t>(id));
}

std::uint64_t SortedArrayDictionary::size() const noexcept {
  return keys_.size();
}

std::span<const SeedKey> SortedArrayDictionary::keys() const noexcept {
  return keys_;
}

} // namespace aims::index
