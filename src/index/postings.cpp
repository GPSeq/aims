#include "aims/index/postings.hpp"


#include <algorithm>
#include <cassert>
#include <iterator>
#include <stdexcept>

namespace aims::index {

PostingStore::PostingStore(const PostingStore& other) {
  std::lock_guard<std::mutex> lock(*other.cache_mutex_);
  owner_ = other.owner_;
  data_ = other.data_;
  offsets_ = other.offsets_;
  posting_counts_ = other.posting_counts_;
  max_cached_blocks_ = other.max_cached_blocks_;
  max_cached_bytes_ = other.max_cached_bytes_;
}

PostingStore& PostingStore::operator=(const PostingStore& other) {
  if (this != &other) {
    PostingStore copy(other);
    *this = std::move(copy);
  }
  return *this;
}

PostingView::PostingView(std::span<const Posting> postings) noexcept : postings_(postings) {}

PostingView::PostingView(std::shared_ptr<const std::vector<Posting>> owned_postings,
                         std::uint64_t encoded_bytes) noexcept
    : owned_postings_(std::move(owned_postings)),
      postings_(*owned_postings_),
      encoded_bytes_(encoded_bytes) {}

std::uint64_t PostingView::size() const noexcept {
  return postings_.size();
}

std::uint64_t PostingView::bytes() const noexcept {
  return encoded_bytes_ == 0 ? postings_.size_bytes() : encoded_bytes_;
}

std::span<const Posting> PostingView::span() const noexcept {
  return postings_;
}

void PostingStore::build(std::vector<std::vector<Posting>> postings_by_seed) {
  codecs::PostingBlockCodec codec;
  std::vector<std::uint8_t> blob;
  std::vector<std::uint64_t> offsets;
  std::vector<std::uint64_t> counts;
  offsets.reserve(postings_by_seed.size() + 1U);
  counts.reserve(postings_by_seed.size());
  offsets.push_back(0);
  for (auto& postings : postings_by_seed) {
    std::sort(postings.begin(), postings.end());
    codec.encode_append(postings, blob);
    offsets.push_back(blob.size());
    counts.push_back(postings.size());
  }
  build_contiguous(std::move(blob), std::move(offsets), std::move(counts));
}

void PostingStore::build_encoded(std::vector<std::vector<std::uint8_t>> encoded_blocks,
                                 std::vector<std::uint64_t> posting_counts) {
  if (encoded_blocks.size() != posting_counts.size()) {
    throw std::invalid_argument("encoded posting blocks and counts must have equal length");
  }
  std::size_t total = 0;
  for (const auto& block : encoded_blocks) {
    total += block.size();
  }
  std::vector<std::uint8_t> blob;
  blob.reserve(total);
  std::vector<std::uint64_t> offsets;
  offsets.reserve(encoded_blocks.size() + 1U);
  offsets.push_back(0);
  for (auto& block : encoded_blocks) {
    blob.insert(blob.end(), block.begin(), block.end());
    offsets.push_back(blob.size());
    std::vector<std::uint8_t>().swap(block);
  }
  build_contiguous(std::move(blob), std::move(offsets), std::move(posting_counts));
}

void PostingStore::build_contiguous(std::vector<std::uint8_t> blob,
                                    std::vector<std::uint64_t> offsets,
                                    std::vector<std::uint64_t> posting_counts) {
  auto owned = std::make_shared<const std::vector<std::uint8_t>>(std::move(blob));
  const auto* data = owned->data();
  const auto size = owned->size();
  if (offsets.empty() || offsets.back() != size) {
    throw std::invalid_argument("posting block offsets must end at the region size");
  }
  adopt_region(std::move(owned), data, std::move(offsets), std::move(posting_counts));
}

void PostingStore::build_contiguous_ref(std::shared_ptr<const void> owner,
                                        const std::uint8_t* data,
                                        std::vector<std::uint64_t> offsets,
                                        std::vector<std::uint64_t> posting_counts) {
  adopt_region(std::move(owner), data, std::move(offsets), std::move(posting_counts));
}

void PostingStore::adopt_region(std::shared_ptr<const void> owner,
                                const std::uint8_t* data,
                                std::vector<std::uint64_t> offsets,
                                std::vector<std::uint64_t> posting_counts) {
  if (offsets.size() != posting_counts.size() + 1U || offsets.front() != 0) {
    throw std::invalid_argument("posting block offsets and counts are inconsistent");
  }
  for (std::size_t i = 1; i < offsets.size(); ++i) {
    if (offsets[i] < offsets[i - 1U]) {
      throw std::invalid_argument("posting block offsets must be non-decreasing");
    }
  }
  if (data == nullptr && offsets.back() != 0) {
    throw std::invalid_argument("posting block region is null");
  }
  // Building is not concurrent with reads; recreate sync primitives for moved-from stores.
  if (!cache_mutex_) {
    cache_mutex_ = std::make_shared<std::mutex>();
    cache_cv_ = std::make_shared<std::condition_variable>();
  }
  owner_ = std::move(owner);
  data_ = data;
  offsets_ = std::move(offsets);
  posting_counts_ = std::move(posting_counts);
  reset_cache_state();
}

void PostingStore::reset_cache_state() {
  cache_lru_.clear();
  cache_index_.clear();
  decoding_ids_.clear();
  active_cache_readers_.clear();
  cached_bytes_ = 0;
}

std::size_t PostingStore::checked_index(SeedId id) const {
  if (id >= posting_counts_.size()) {
    throw std::out_of_range("posting block id out of range");
  }
  return static_cast<std::size_t>(id);
}

void PostingStore::set_cache_limit(std::uint64_t max_decoded_blocks) const {
  std::lock_guard<std::mutex> lock(*cache_mutex_);
  max_cached_blocks_ = max_decoded_blocks;
  trim_cache_locked();
}

void PostingStore::set_cache_byte_limit(std::uint64_t max_decoded_bytes) const {
  std::lock_guard<std::mutex> lock(*cache_mutex_);
  max_cached_bytes_ = max_decoded_bytes;
  trim_cache_locked();
}

void PostingStore::clear_cache() const {
  std::lock_guard<std::mutex> lock(*cache_mutex_);
  cache_lru_.clear();
  cache_index_.clear();
  cached_bytes_ = 0;
}

PostingView PostingStore::fetch(SeedId id) const {
  const auto index = checked_index(id);
  bool decoded_here = false;
  auto decoded = cache_get_or_decode(id, decoded_here);
  return PostingView{std::move(decoded), offsets_[index + 1U] - offsets_[index]};
}

PostingView PostingStore::fetch_doc_only(SeedId id) const {
  return fetch(id);
}

std::uint64_t PostingStore::size() const noexcept {
  return posting_counts_.size();
}

std::span<const std::uint8_t> PostingStore::encoded_block(SeedId id) const {
  return block_bytes(checked_index(id));
}

std::span<const std::uint8_t> PostingStore::encoded_region() const noexcept {
  return std::span<const std::uint8_t>(data_, static_cast<std::size_t>(offsets_.back()));
}

std::span<const std::uint64_t> PostingStore::block_offsets() const noexcept {
  return offsets_;
}

std::uint64_t PostingStore::posting_count(SeedId id) const {
  return posting_counts_[checked_index(id)];
}

std::span<const std::uint64_t> PostingStore::posting_counts() const noexcept {
  return posting_counts_;
}

std::span<const std::uint8_t> PostingStore::block_bytes(std::size_t index) const noexcept {
  return std::span<const std::uint8_t>(
      data_ + offsets_[index], static_cast<std::size_t>(offsets_[index + 1U] - offsets_[index]));
}

std::shared_ptr<const std::vector<Posting>> PostingStore::decode_block(std::size_t index) const {
  codecs::PostingBlockCodec codec;
  return std::make_shared<const std::vector<Posting>>(
      codec.decode(block_bytes(index), posting_counts_[index]));
}

void PostingStore::cache_put_locked(
    SeedId id,
    std::shared_ptr<const std::vector<Posting>> postings) const {
  if (max_cached_blocks_ == 0 && max_cached_bytes_ == 0) {
    return;
  }
  if (auto found = cache_index_.find(id); found != cache_index_.end()) {
    cached_bytes_ -= found->second->decoded_bytes;
    cache_lru_.erase(found->second);
    cache_index_.erase(found);
  }
  const auto decoded_bytes =
      static_cast<std::uint64_t>(postings->size() * sizeof(Posting));
  // An entry that cannot fit on its own would make a byte-bounded cache
  // permanently exceed its contract. Serve it to the current caller without
  // retaining it instead.
  if (max_cached_bytes_ != 0 && decoded_bytes > max_cached_bytes_) {
    return;
  }
  cache_lru_.push_front(CacheEntry{
      .id = id,
      .postings = std::move(postings),
      .decoded_bytes = decoded_bytes,
  });
  cache_index_[id] = cache_lru_.begin();
  cached_bytes_ += decoded_bytes;
  trim_cache_locked();
}

bool PostingStore::cache_enabled() const {
  std::lock_guard<std::mutex> lock(*cache_mutex_);
  return max_cached_blocks_ != 0 || max_cached_bytes_ != 0;
}

std::shared_ptr<const std::vector<Posting>> PostingStore::cache_get_or_decode(
    SeedId id,
    bool& decoded_here,
    bool pin_reader) const {
  const auto index = static_cast<std::size_t>(id);
  std::unique_lock<std::mutex> lock(*cache_mutex_);
  while (true) {
    if (const auto found = cache_index_.find(id); found != cache_index_.end()) {
      cache_lru_.splice(cache_lru_.begin(), cache_lru_, found->second);
      auto postings = found->second->postings;
      if (pin_reader) {
        ++active_cache_readers_[id];
      }
      decoded_here = false;
      return postings;
    }
    if (max_cached_blocks_ == 0 && max_cached_bytes_ == 0) {
      lock.unlock();
      decoded_here = true;
      return decode_block(index);
    }
    if (decoding_ids_.insert(id).second) {
      break;
    }
    cache_cv_->wait(lock);
  }

  lock.unlock();
  std::shared_ptr<const std::vector<Posting>> decoded;
  try {
    decoded = decode_block(index);
  } catch (...) {
    lock.lock();
    decoding_ids_.erase(id);
    lock.unlock();
    cache_cv_->notify_all();
    throw;
  }

  lock.lock();
  cache_put_locked(id, decoded);
  if (pin_reader && cache_index_.contains(id)) {
    ++active_cache_readers_[id];
  }
  decoding_ids_.erase(id);
  lock.unlock();
  cache_cv_->notify_all();
  decoded_here = true;
  return decoded;
}

void PostingStore::release_cache_reader(SeedId id) const {
  std::lock_guard<std::mutex> lock(*cache_mutex_);
  const auto found = active_cache_readers_.find(id);
  if (found == active_cache_readers_.end()) {
    return;
  }
  if (--found->second == 0) {
    active_cache_readers_.erase(found);
  }
  trim_cache_locked();
}

void PostingStore::trim_cache_locked() const {
  const auto exceeds_limit = [&] {
    const bool disabled = max_cached_blocks_ == 0 && max_cached_bytes_ == 0;
    return disabled ||
           (max_cached_blocks_ != 0 && cache_lru_.size() > max_cached_blocks_) ||
           (max_cached_bytes_ != 0 && cached_bytes_ > max_cached_bytes_);
  };
  while (!cache_lru_.empty() && exceeds_limit()) {
    auto evict = std::prev(cache_lru_.end());
    while (active_cache_readers_.contains(evict->id)) {
      if (evict == cache_lru_.begin()) {
        return;
      }
      --evict;
    }
    cached_bytes_ -= evict->decoded_bytes;
    cache_index_.erase(evict->id);
    cache_lru_.erase(evict);
  }
}

} // namespace aims::index
