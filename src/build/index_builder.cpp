#include "aims/build/index_builder.hpp"

#include <algorithm>
#include <cstdint>
#include <exception>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <utility>

#include "aims/codecs/posting_block_codec.hpp"
#include "aims/seeds/dna.hpp"
#include "aims/seeds/kmer_generator.hpp"

namespace aims::build {

// Convert raw collection frequency into the frequency class used by query policies.
FrequencyClass classify_frequency(std::uint64_t cf, const FrequencyThresholds& thresholds) {
  // Seeds occurring at most twice are highly selective and should usually be queried first.
  if (cf <= thresholds.rare_max) {
    return FrequencyClass::Rare;
  }
  // Medium seeds are still useful exact evidence but cost more postings.
  if (cf <= thresholds.medium_max) {
    return FrequencyClass::Medium;
  }
  // Hot seeds may still help recall, but they are expensive enough to make policy visible.
  if (cf <= thresholds.hot_max) {
    return FrequencyClass::Hot;
  }
  // Very hot seeds are usually repetitive sequence evidence and should be budgeted carefully.
  return FrequencyClass::VeryHot;
}

namespace {

void validate_thread_count(const KmerBuildOptions& options) {
  if (options.thread_count == 0) {
    throw std::invalid_argument("thread_count must be greater than zero");
  }
  if (options.thread_count > static_cast<std::uint32_t>(std::numeric_limits<int>::max())) {
    throw std::invalid_argument("thread_count is too large for OpenMP");
  }
#ifndef AIMS_HAS_OPENMP
  if (options.thread_count > 1) {
    throw std::invalid_argument("--threads requires configuring with AIMS_ENABLE_OPENMP=ON");
  }
#endif
}

std::int64_t checked_parallel_layer_count(std::size_t size) {
  if (size > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max())) {
    throw std::runtime_error("too many index layers");
  }
  return static_cast<std::int64_t>(size);
}

// Exceptions must not escape an OpenMP structured block (that calls std::terminate), so each
// iteration's body runs through this guard and the first exception is rethrown afterwards.
class ParallelExceptionGuard {
public:
  template <typename Body>
  void run(Body&& body) noexcept {
    try {
      body();
    } catch (...) {
      const std::lock_guard lock(mutex_);
      if (!exception_) {
        exception_ = std::current_exception();
      }
    }
  }
  void rethrow_if_any() const {
    if (exception_) {
      std::rethrow_exception(exception_);
    }
  }

private:
  std::mutex mutex_;
  std::exception_ptr exception_;
};

std::uint64_t document_frequency_for_sorted_postings(
    std::span<const index::Posting> posting_list) {
  std::uint64_t document_frequency = 0;
  DocumentId previous_document = 0;
  bool has_previous = false;
  for (const auto& posting : posting_list) {
    if (!has_previous || posting.document_id != previous_document) {
      ++document_frequency;
      previous_document = posting.document_id;
      has_previous = true;
    }
  }
  return document_frequency;
}

} // namespace

FixedKIndex build_fixed_k_exact(std::span<const io::FastaRecord> records, std::uint16_t k) {
  return build_fixed_k_exact(records, k, KmerBuildOptions{});
}

FixedKIndex build_fixed_k_exact(std::span<const io::FastaRecord> records,
                                std::uint16_t k,
                                const KmerBuildOptions& options) {
  const std::uint16_t k_values[] = {k};
  auto index = build_kmer_exact(records, k_values, options);
  return std::move(index.layers.front());
}

KmerExactIndexBuilder::KmerExactIndexBuilder(std::span<const std::uint16_t> k_values,
                                             const KmerBuildOptions& options)
    : options_(options) {
  validate_thread_count(options_);
  // Multi-k indexes need at least one layer to be meaningful.
  if (k_values.empty()) {
    throw std::invalid_argument("at least one k value is required");
  }
  layers_.reserve(k_values.size());
  for (const auto k : k_values) {
    layers_.push_back(LayerAccumulator{.k = k, .entries = {}});
  }
}

void KmerExactIndexBuilder::add_records(std::span<const io::FastaRecord> records) {
  if (records.empty()) {
    return;
  }
  const auto first_record = sequences_.size();
  if (first_record + records.size() > std::numeric_limits<std::uint32_t>::max()) {
    throw std::length_error("too many reference records for the index builder");
  }
  std::size_t total_bases = 0;
  sequences_.reserve(sequences_.size() + records.size());
  for (const auto& record : records) {
    // Positions are packed with the strand into 32 bits during construction.
    if (record.sequence.size() > (std::size_t{1} << 31U)) {
      throw std::length_error("reference sequence longer than 2^31 bases: " + record.name);
    }
    total_bases += record.sequence.size();
    sequences_.push_back(SequenceMetadata{
        .document_id = record.document_id,
        .sequence_id = record.sequence_id,
        .name = record.name,
        .length = record.sequence.size(),
    });
  }
  document_count_ += records.size();
  const auto layer_count = checked_parallel_layer_count(layers_.size());
  ParallelExceptionGuard guard;
#ifdef AIMS_HAS_OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(static_cast<int>(options_.thread_count)) \
    if (options_.thread_count > 1 && layers_.size() > 1)
#endif
  for (std::int64_t i = 0; i < layer_count; ++i) guard.run([&] {
    auto& layer = layers_[static_cast<std::size_t>(i)];
    if (!seeds::can_encode_k(layer.k)) {
      return;
    }
    // Grow geometrically: exact per-chunk reserves would copy the array once per chunk.
    const auto needed = layer.entries.size() + total_bases;
    if (needed > layer.entries.capacity()) {
      layer.entries.reserve(std::max(needed, layer.entries.capacity() + layer.entries.capacity() / 2U));
    }
    for (std::size_t r = 0; r < records.size(); ++r) {
      const auto record_index = static_cast<std::uint32_t>(first_record + r);
      seeds::visit_kmers(records[r].sequence, layer.k, true,
                         [&](EncodedSeed value, Position position, Strand strand) {
                           layer.entries.push_back(OccurrenceEntry{
                               .value = value,
                               .record = record_index,
                               .position_strand = static_cast<std::uint32_t>(
                                   (position << 1U) | static_cast<Position>(strand)),
                           });
                         });
    }
  });
  guard.rethrow_if_any();
}

FixedKIndex KmerExactIndexBuilder::finish_layer(LayerAccumulator& layer) const {
  auto& entries = layer.entries;
  // Order by seed value, then by generation order (record, position) so each run is already
  // in posting order whenever document IDs increase with record order.
  std::sort(entries.begin(), entries.end(), [](const auto& lhs, const auto& rhs) {
    if (lhs.value != rhs.value) {
      return lhs.value < rhs.value;
    }
    if (lhs.record != rhs.record) {
      return lhs.record < rhs.record;
    }
    return lhs.position_strand < rhs.position_strand;
  });

  std::vector<SeedKey> keys;
  std::vector<index::SeedMetadata> metadata;
  std::vector<std::uint8_t> blob;
  std::vector<std::uint64_t> offsets{0};
  std::vector<std::uint64_t> posting_counts;
  blob.reserve(entries.size() * 4U);
  codecs::PostingBlockCodec posting_codec;
  std::vector<index::Posting> run;

  for (std::size_t begin = 0; begin < entries.size();) {
    const auto value = entries[begin].value;
    auto end = begin + 1U;
    while (end < entries.size() && entries[end].value == value) {
      ++end;
    }
    run.clear();
    for (auto i = begin; i < end; ++i) {
      const auto& entry = entries[i];
      const auto& sequence = sequences_[entry.record];
      run.push_back(index::Posting{
          .document_id = sequence.document_id,
          .sequence_id = sequence.sequence_id,
          .position = static_cast<Position>(entry.position_strand >> 1U),
          .strand = static_cast<Strand>(entry.position_strand & 1U),
      });
    }
    // Sorting is required for deterministic output and delta compression.
    if (!std::is_sorted(run.begin(), run.end())) {
      std::sort(run.begin(), run.end());
    }
    const auto before = blob.size();
    posting_codec.encode_append(run, blob);
    const auto collection_frequency = static_cast<std::uint64_t>(run.size());
    keys.push_back(SeedKey{.value = value, .family = SeedFamily::Kmer, .k = layer.k});
    metadata.push_back(index::SeedMetadata{
        .document_frequency = document_frequency_for_sorted_postings(run),
        .collection_frequency = collection_frequency,
        .estimated_posting_bytes = blob.size() - before,
        .frequency_class = classify_frequency(collection_frequency, options_.frequency_thresholds),
    });
    offsets.push_back(blob.size());
    posting_counts.push_back(collection_frequency);
    begin = end;
  }
  std::vector<OccurrenceEntry>().swap(entries);
  blob.shrink_to_fit();

  FixedKIndex index;
  index.k = layer.k;
  index.document_count = document_count_;
  index.dictionary.build(std::move(keys), std::move(metadata));
  index.postings.build_contiguous(std::move(blob), std::move(offsets), std::move(posting_counts));
  return index;
}

KmerExactIndex KmerExactIndexBuilder::finish() {
  KmerExactIndex index;
  index.document_count = document_count_;
  index.layers.resize(layers_.size());
  // Build each fixed-k layer independently so ablation and per-k metrics remain clean.
  const auto layer_count = checked_parallel_layer_count(layers_.size());
  ParallelExceptionGuard guard;
#ifdef AIMS_HAS_OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(static_cast<int>(options_.thread_count)) \
    if (options_.thread_count > 1 && layers_.size() > 1)
#endif
  for (std::int64_t i = 0; i < layer_count; ++i) guard.run([&] {
    index.layers[static_cast<std::size_t>(i)] =
        finish_layer(layers_[static_cast<std::size_t>(i)]);
  });
  guard.rethrow_if_any();
  index.sequences = std::move(sequences_);
  return index;
}

KmerExactIndex build_kmer_exact(std::span<const io::FastaRecord> records,
                                std::span<const std::uint16_t> k_values) {
  return build_kmer_exact(records, k_values, KmerBuildOptions{});
}

KmerExactIndex build_kmer_exact(std::span<const io::FastaRecord> records,
                                std::span<const std::uint16_t> k_values,
                                const KmerBuildOptions& options) {
  KmerExactIndexBuilder builder(k_values, options);
  builder.add_records(records);
  return builder.finish();
}

KmerExactIndex build_kmer_exact_from_sequence_file(const std::filesystem::path& path,
                                                  std::span<const std::uint16_t> k_values,
                                                  const KmerBuildOptions& options,
                                                  std::size_t max_records_per_chunk) {
  KmerExactIndexBuilder builder(k_values, options);
  io::read_sequence_chunks(path, max_records_per_chunk,
                           [&](std::span<const io::FastaRecord> records) {
                             builder.add_records(records);
                           });
  return builder.finish();
}

} // namespace aims::build
