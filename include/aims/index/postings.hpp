#pragma once

#include <condition_variable>
#include <cstdint>
#include <list>
#include <memory>
#include <mutex>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "aims/codecs/posting_block_codec.hpp"
#include "aims/index/posting.hpp"
#include "aims/types.hpp"

namespace aims::index {

class PostingView {
public:
  explicit PostingView(std::span<const Posting> postings) noexcept;
  PostingView(std::shared_ptr<const std::vector<Posting>> owned_postings,
              std::uint64_t encoded_bytes) noexcept;
  [[nodiscard]] auto begin() const noexcept { return postings_.begin(); }
  [[nodiscard]] auto end() const noexcept { return postings_.end(); }
  [[nodiscard]] std::uint64_t size() const noexcept;
  [[nodiscard]] std::uint64_t bytes() const noexcept;
  [[nodiscard]] std::span<const Posting> span() const noexcept;

private:
  std::shared_ptr<const std::vector<Posting>> owned_postings_{};
  std::span<const Posting> postings_;
  std::uint64_t encoded_bytes_{0};
};

/**
 * Compressed posting storage for one k layer.
 *
 * All blocks live in one immutable contiguous byte region (an owned buffer, a whole-file read
 * buffer, or a memory-mapped file) addressed by an offset table. Because the region is
 * immutable and reference-counted, copies share it instead of duplicating bytes.
 */
class PostingStore {
public:
  PostingStore() = default;
  /** Copies share the immutable block storage; decoded-block caches are not copied. */
  PostingStore(const PostingStore& other);
  PostingStore& operator=(const PostingStore& other);
  PostingStore(PostingStore&&) noexcept = default;
  PostingStore& operator=(PostingStore&&) noexcept = default;

  struct ReadStats {
    std::uint64_t postings_decoded{0};
    std::uint64_t encoded_bytes_read{0};
  };

  /** Sort and encode raw posting lists into a contiguous owned block region. */
  void build(std::vector<std::vector<Posting>> postings_by_seed);
  /** Pack separately encoded blocks into a contiguous owned block region. */
  void build_encoded(std::vector<std::vector<std::uint8_t>> encoded_blocks,
                     std::vector<std::uint64_t> posting_counts);
  /**
   * Adopt an owned contiguous block region.
   * @param blob Concatenated encoded blocks.
   * @param offsets posting_counts.size() + 1 monotonically increasing offsets into blob,
   *        starting at 0 and ending at blob.size().
   * @param posting_counts Logical posting count per block.
   * @throws std::invalid_argument if the offsets are inconsistent.
   */
  void build_contiguous(std::vector<std::uint8_t> blob,
                        std::vector<std::uint64_t> offsets,
                        std::vector<std::uint64_t> posting_counts);
  /**
   * Reference an externally owned contiguous block region (e.g. a mapped file) without copying.
   * @param owner Keeps `data` alive for the lifetime of this store and its copies.
   * @param data Start of the block region.
   * @param offsets As for build_contiguous, relative to `data`.
   * @param posting_counts Logical posting count per block.
   */
  void build_contiguous_ref(std::shared_ptr<const void> owner,
                            const std::uint8_t* data,
                            std::vector<std::uint64_t> offsets,
                            std::vector<std::uint64_t> posting_counts);

  void set_cache_limit(std::uint64_t max_decoded_blocks) const;
  void set_cache_byte_limit(std::uint64_t max_decoded_bytes) const;
  void clear_cache() const;
  [[nodiscard]] PostingView fetch(SeedId id) const;
  [[nodiscard]] PostingView fetch_doc_only(SeedId id) const;

  /**
   * @brief Stream postings from one compressed block into a visitor callback.
   * @param id Seed identifier whose posting block should be decoded.
   * @param visitor Callable invoked once per decoded posting; inlined into the decode loop.
   * @throws std::runtime_error if the compressed posting block is malformed.
   * @return ReadStats with logical postings decoded and compressed bytes read.
   */
  template <typename Visitor>
  [[nodiscard]] ReadStats visit_postings(SeedId id, Visitor&& visitor) const {
    const auto index = checked_index(id);
    const auto count = posting_counts_[index];
    const auto encoded_size = offsets_[index + 1U] - offsets_[index];
    if (cache_enabled()) {
      bool decoded_here = false;
      auto decoded = cache_get_or_decode(id, decoded_here, true);
      const ReaderPin pin{this, id};
      for (const auto& posting : *decoded) {
        visitor(posting);
      }
      return ReadStats{
          .postings_decoded = decoded_here ? count : 0,
          .encoded_bytes_read = decoded_here ? encoded_size : 0,
      };
    }
    codecs::PostingBlockCodec{}.visit(block_bytes(index), count, visitor);
    return ReadStats{.postings_decoded = count, .encoded_bytes_read = encoded_size};
  }

  [[nodiscard]] std::uint64_t size() const noexcept;
  /** Return a zero-copy view of one compressed block, regardless of its backing store. */
  [[nodiscard]] std::span<const std::uint8_t> encoded_block(SeedId id) const;
  /** Return the whole contiguous compressed region; block i spans [offsets[i], offsets[i+1]). */
  [[nodiscard]] std::span<const std::uint8_t> encoded_region() const noexcept;
  [[nodiscard]] std::span<const std::uint64_t> block_offsets() const noexcept;
  /** Return the logical number of postings declared for one compressed block. */
  [[nodiscard]] std::uint64_t posting_count(SeedId id) const;
  [[nodiscard]] std::span<const std::uint64_t> posting_counts() const noexcept;

private:
  struct CacheEntry {
    SeedId id{0};
    std::shared_ptr<const std::vector<Posting>> postings;
    std::uint64_t decoded_bytes{0};
  };

  // Releases a cache reader pin on scope exit, including when a visitor throws.
  struct ReaderPin {
    const PostingStore* store;
    SeedId id;
    ReaderPin(const PostingStore* s, SeedId i) : store(s), id(i) {}
    ReaderPin(const ReaderPin&) = delete;
    ReaderPin& operator=(const ReaderPin&) = delete;
    ~ReaderPin() { store->release_cache_reader(id); }
  };

  void adopt_region(std::shared_ptr<const void> owner,
                    const std::uint8_t* data,
                    std::vector<std::uint64_t> offsets,
                    std::vector<std::uint64_t> posting_counts);
  void reset_cache_state();
  [[nodiscard]] std::size_t checked_index(SeedId id) const;
  [[nodiscard]] std::span<const std::uint8_t> block_bytes(std::size_t index) const noexcept;
  [[nodiscard]] std::shared_ptr<const std::vector<Posting>> decode_block(std::size_t index) const;
  void cache_put_locked(SeedId id,
                        std::shared_ptr<const std::vector<Posting>> postings) const;
  [[nodiscard]] std::shared_ptr<const std::vector<Posting>> cache_get_or_decode(
      SeedId id,
      bool& decoded_here,
      bool pin_reader = false) const;
  void release_cache_reader(SeedId id) const;
  [[nodiscard]] bool cache_enabled() const;
  void trim_cache_locked() const;

  // Immutable backing storage shared by copies.
  std::shared_ptr<const void> owner_{};
  const std::uint8_t* data_{nullptr};
  std::vector<std::uint64_t> offsets_{0};
  std::vector<std::uint64_t> posting_counts_{};

  mutable std::uint64_t max_cached_blocks_{0};
  mutable std::uint64_t max_cached_bytes_{0};
  mutable std::uint64_t cached_bytes_{0};
  mutable std::shared_ptr<std::mutex> cache_mutex_{std::make_shared<std::mutex>()};
  mutable std::shared_ptr<std::condition_variable> cache_cv_{
      std::make_shared<std::condition_variable>()};
  mutable std::list<CacheEntry> cache_lru_{};
  mutable std::unordered_map<SeedId, std::list<CacheEntry>::iterator> cache_index_{};
  mutable std::unordered_set<SeedId> decoding_ids_{};
  mutable std::unordered_map<SeedId, std::uint64_t> active_cache_readers_{};
};

} // namespace aims::index
