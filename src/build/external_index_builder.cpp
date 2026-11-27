#include "aims/build/external_index_builder.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <new>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "aims/codecs/posting_block_codec.hpp"
#include "aims/io/fasta.hpp"
#include "aims/seeds/dna.hpp"
#include "aims/seeds/kmer_generator.hpp"
#include "aims/serialization/index_format.hpp"

namespace aims::build {
namespace {

// One k-mer occurrence. Kept trivially copyable so runs are written and read as raw records.
struct Entry {
  EncodedSeed value{0};
  std::uint32_t record{0};          // index into the sequence metadata table
  std::uint32_t position_strand{0}; // (position << 1) | strand
};
static_assert(sizeof(Entry) == 16);

inline bool entry_less(const Entry& lhs, const Entry& rhs) noexcept {
  if (lhs.value != rhs.value) {
    return lhs.value < rhs.value;
  }
  if (lhs.record != rhs.record) {
    return lhs.record < rhs.record;
  }
  return lhs.position_strand < rhs.position_strand;
}

constexpr std::size_t max_run_files = 1000;
// Progress granularity for per-item loops (bases, occurrences).
constexpr std::uint64_t progress_interval_items = std::uint64_t{1} << 24U;

// Removes the private scratch directory (runs and staging files) on every exit path.
class ScratchDirectory {
public:
  ScratchDirectory(const std::filesystem::path& parent, const std::string& base) {
    static std::atomic<std::uint64_t> counter{0};
    const auto stamp = static_cast<std::uint64_t>(
        std::chrono::steady_clock::now().time_since_epoch().count());
    for (std::uint64_t attempt = 0; attempt < 100; ++attempt) {
      auto candidate =
          parent / (base + ".build-tmp." + std::to_string(stamp + counter.fetch_add(1) + attempt));
      std::error_code error;
      if (std::filesystem::create_directory(candidate, error)) {
        path_ = std::move(candidate);
        return;
      }
    }
    throw std::runtime_error("failed to create temporary build directory in: " + parent.string());
  }
  ~ScratchDirectory() {
    std::error_code ignored;
    std::filesystem::remove_all(path_, ignored);
  }
  ScratchDirectory(const ScratchDirectory&) = delete;
  ScratchDirectory& operator=(const ScratchDirectory&) = delete;

  [[nodiscard]] const std::filesystem::path& path() const noexcept { return path_; }

private:
  std::filesystem::path path_;
};

struct FileCloser {
  void operator()(std::FILE* file) const noexcept {
    if (file != nullptr) {
      std::fclose(file);
    }
  }
};
using FilePtr = std::unique_ptr<std::FILE, FileCloser>;

FilePtr open_file(const std::filesystem::path& path, const char* mode) {
  FilePtr file(std::fopen(path.c_str(), mode));
  if (!file) {
    throw std::runtime_error("failed to open temporary run file: " + path.string());
  }
  return file;
}

void write_entries(std::FILE* file, const Entry* data, std::size_t count) {
  if (count != 0 && std::fwrite(data, sizeof(Entry), count, file) != count) {
    throw std::runtime_error("failed while writing temporary run file (disk full?)");
  }
}

// Sorts [begin, end) as `slices` independent pieces, in parallel when OpenMP is available.
// Returns the slice boundaries (slices + 1 offsets).
std::vector<std::size_t> sort_slices(std::vector<Entry>& buffer, std::uint32_t threads) {
  constexpr std::size_t min_slice = std::size_t{1} << 20U;
  const auto size = buffer.size();
  std::size_t slices = std::max<std::size_t>(1, std::min<std::size_t>(threads, size / min_slice));
  std::vector<std::size_t> bounds(slices + 1U);
  for (std::size_t i = 0; i <= slices; ++i) {
    bounds[i] = size / slices * i + std::min(i, size % slices);
  }
  const auto count = static_cast<std::int64_t>(slices);
#ifdef AIMS_HAS_OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(static_cast<int>(slices)) if (slices > 1)
#endif
  for (std::int64_t i = 0; i < count; ++i) {
    const auto first = bounds[static_cast<std::size_t>(i)];
    const auto last = bounds[static_cast<std::size_t>(i) + 1U];
    std::sort(buffer.begin() + static_cast<std::ptrdiff_t>(first),
              buffer.begin() + static_cast<std::ptrdiff_t>(last), entry_less);
  }
  return bounds;
}

// A sorted stream of entries backed either by a run file or by a sorted slice in memory.
class Cursor {
public:
  Cursor(const Entry* begin, const Entry* end) : memory_(begin), memory_end_(end) {}
  Cursor(FilePtr file, std::size_t buffer_entries)
      : file_(std::move(file)), buffer_(buffer_entries) {}

  bool next(Entry& out) {
    if (!file_) {
      if (memory_ == memory_end_) {
        return false;
      }
      out = *memory_++;
      return true;
    }
    if (pos_ == len_) {
      len_ = std::fread(buffer_.data(), sizeof(Entry), buffer_.size(), file_.get());
      pos_ = 0;
      if (len_ == 0) {
        if (std::ferror(file_.get()) != 0) {
          throw std::runtime_error("failed while reading temporary run file");
        }
        return false;
      }
    }
    out = buffer_[pos_++];
    return true;
  }

private:
  const Entry* memory_{nullptr};
  const Entry* memory_end_{nullptr};
  FilePtr file_{};
  std::vector<Entry> buffer_{};
  std::size_t pos_{0};
  std::size_t len_{0};
};

// K-way merge of sorted cursors, calling sink(entry) in global sorted order.
template <typename Sink>
void merge_cursors(std::vector<Cursor>& cursors, Sink&& sink) {
  struct Head {
    Entry entry;
    std::size_t source;
  };
  const auto greater = [](const Head& lhs, const Head& rhs) {
    return entry_less(rhs.entry, lhs.entry);
  };
  std::priority_queue<Head, std::vector<Head>, decltype(greater)> heap(greater);
  for (std::size_t i = 0; i < cursors.size(); ++i) {
    Entry entry;
    if (cursors[i].next(entry)) {
      heap.push(Head{entry, i});
    }
  }
  while (!heap.empty()) {
    const auto head = heap.top();
    heap.pop();
    sink(head.entry);
    Entry entry;
    if (cursors[head.source].next(entry)) {
      heap.push(Head{entry, head.source});
    }
  }
}

// Sort the buffer and write it as one sorted run file.
void spill_run(std::vector<Entry>& buffer,
               std::uint32_t threads,
               const std::filesystem::path& run_path) {
  const auto bounds = sort_slices(buffer, threads);
  auto file = open_file(run_path, "wb");
  if (bounds.size() == 2U) {
    write_entries(file.get(), buffer.data(), buffer.size());
  } else {
    std::vector<Cursor> cursors;
    cursors.reserve(bounds.size() - 1U);
    for (std::size_t i = 0; i + 1U < bounds.size(); ++i) {
      cursors.emplace_back(buffer.data() + bounds[i], buffer.data() + bounds[i + 1U]);
    }
    std::vector<Entry> out;
    out.reserve(std::size_t{1} << 16U);
    merge_cursors(cursors, [&](const Entry& entry) {
      out.push_back(entry);
      if (out.size() == out.capacity()) {
        write_entries(file.get(), out.data(), out.size());
        out.clear();
      }
    });
    write_entries(file.get(), out.data(), out.size());
  }
  if (std::fflush(file.get()) != 0) {
    throw std::runtime_error("failed while writing temporary run file (disk full?)");
  }
  buffer.clear();
}

// Groups merged entries by seed value and streams each posting block into the index writer.
class LayerEmitter {
public:
  LayerEmitter(serialization::KmerIndexStreamWriter& writer,
               std::span<const SequenceMetadata> sequences,
               const FrequencyThresholds& thresholds)
      : writer_(writer), sequences_(sequences), thresholds_(thresholds) {}

  void add(const Entry& entry) {
    if (has_current_ && entry.value != current_) {
      emit();
    }
    current_ = entry.value;
    has_current_ = true;
    const auto& sequence = sequences_[entry.record];
    run_.push_back(index::Posting{
        .document_id = sequence.document_id,
        .sequence_id = sequence.sequence_id,
        .position = static_cast<Position>(entry.position_strand >> 1U),
        .strand = static_cast<Strand>(entry.position_strand & 1U),
    });
  }

  void finish() {
    if (has_current_) {
      emit();
    }
  }

  [[nodiscard]] std::uint64_t distinct_seeds() const noexcept { return distinct_; }

private:
  void emit() {
    if (!std::is_sorted(run_.begin(), run_.end())) {
      std::sort(run_.begin(), run_.end());
    }
    block_.clear();
    codec_.encode_append(run_, block_);
    std::uint64_t document_frequency = 0;
    for (std::size_t i = 0; i < run_.size(); ++i) {
      if (i == 0 || run_[i].document_id != run_[i - 1U].document_id) {
        ++document_frequency;
      }
    }
    const auto collection_frequency = static_cast<std::uint64_t>(run_.size());
    writer_.append_seed(current_,
                        index::SeedMetadata{
                            .document_frequency = document_frequency,
                            .collection_frequency = collection_frequency,
                            .estimated_posting_bytes = block_.size(),
                            .frequency_class = classify_frequency(collection_frequency, thresholds_),
                        },
                        block_);
    ++distinct_;
    run_.clear();
    has_current_ = false;
  }

  serialization::KmerIndexStreamWriter& writer_;
  std::span<const SequenceMetadata> sequences_;
  FrequencyThresholds thresholds_;
  codecs::PostingBlockCodec codec_{};
  std::vector<index::Posting> run_{};
  std::vector<std::uint8_t> block_{};
  EncodedSeed current_{0};
  bool has_current_{false};
  std::uint64_t distinct_{0};
};

void validate_options(const KmerBuildOptions& options, const ExternalBuildOptions& external) {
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
  if (external.memory_budget_bytes < sizeof(Entry) * 1024U) {
    throw std::invalid_argument("memory budget is too small");
  }
  if (external.max_records_per_chunk == 0 || external.max_bases_per_chunk == 0) {
    throw std::invalid_argument("input chunk limits must be greater than zero");
  }
}

std::vector<SequenceMetadata> scan_sequences(const std::filesystem::path& path,
                                             const ExternalBuildOptions& external,
                                             std::size_t layer_count,
                                             std::uint64_t& total_bases) {
  std::vector<SequenceMetadata> sequences;
  total_bases = 0;
  const auto report = [&](std::uint64_t total) {
    if (external.progress) {
      external.progress(ExternalBuildProgress{.stage = ExternalBuildStage::ScanReference,
                                              .layer_count = layer_count,
                                              .done = total_bases,
                                              .total = total});
    }
  };
  report(0);
  io::read_sequence_chunks(
      path, external.max_records_per_chunk, external.max_bases_per_chunk,
      [&](std::span<const io::FastaRecord> records) {
        for (const auto& record : records) {
          total_bases += record.sequence.size();
          // Positions are packed with the strand into 32 bits during construction.
          if (record.sequence.size() > (std::size_t{1} << 31U)) {
            throw std::length_error("reference sequence longer than 2^31 bases: " + record.name);
          }
          if (sequences.size() >= std::numeric_limits<std::uint32_t>::max()) {
            throw std::length_error("too many reference records for the index builder");
          }
          sequences.push_back(SequenceMetadata{
              .document_id = record.document_id,
              .sequence_id = record.sequence_id,
              .name = record.name,
              .length = record.sequence.size(),
          });
        }
        report(0);
      });
  report(total_bases);
  return sequences;
}

} // namespace

ExternalBuildSummary build_kmer_exact_index_file(const std::filesystem::path& sequence_path,
                                                 const std::filesystem::path& output_path,
                                                 std::span<const std::uint16_t> k_values,
                                                 const KmerBuildOptions& options,
                                                 const ExternalBuildOptions& external,
                                                 const ExternalBuildProvenance& provenance) {
  validate_options(options, external);
  if (k_values.empty()) {
    throw std::invalid_argument("at least one k value is required");
  }

  std::uint64_t total_bases = 0;
  const auto sequences = scan_sequences(sequence_path, external, k_values.size(), total_bases);
  ExternalBuildSummary summary;
  summary.document_count = sequences.size();

  const auto output_dir =
      output_path.has_parent_path() ? output_path.parent_path() : std::filesystem::path{"."};
  const ScratchDirectory scratch(external.temp_dir.empty() ? output_dir : external.temp_dir,
                                 output_path.filename().string());

  serialization::KmerIndexStreamWriter writer(output_path, scratch.path());
  std::size_t current_layer = 0;
  std::uint16_t current_k = 0;
  const auto report = [&](ExternalBuildStage stage, std::uint64_t done, std::uint64_t total,
                          std::uint64_t run_index = 0) {
    if (external.progress) {
      external.progress(ExternalBuildProgress{.stage = stage,
                                              .layer_index = current_layer,
                                              .layer_count = k_values.size(),
                                              .k = current_k,
                                              .done = done,
                                              .total = total,
                                              .run_index = run_index});
    }
  };
  if (external.progress) {
    writer.set_progress_callback([&](serialization::KmerIndexStreamWriter::Stage stage,
                                     std::uint64_t done, std::uint64_t total) {
      report(stage == serialization::KmerIndexStreamWriter::Stage::Checksum
                 ? ExternalBuildStage::Checksum
                 : ExternalBuildStage::AssembleLayer,
             done, total);
    });
  }
  writer.write_preamble(summary.document_count, k_values.size(), provenance.source_uri,
                        provenance.source_checksum, provenance.build_command, sequences);

  // A layer never has more occurrences than bases, so small inputs need no full-size buffer.
  const auto capacity = static_cast<std::size_t>(std::max<std::uint64_t>(
      1, std::min<std::uint64_t>(external.memory_budget_bytes / sizeof(Entry), total_bases)));
  std::vector<Entry> buffer;
  try {
    buffer.reserve(capacity);
  } catch (const std::bad_alloc&) {
    throw std::runtime_error("failed to allocate a " +
                             std::to_string(external.memory_budget_bytes >> 20U) +
                             " MiB k-mer sort buffer; lower --memory-gb");
  }

  for (std::size_t layer_index = 0; layer_index < k_values.size(); ++layer_index) {
    const auto k = k_values[layer_index];
    current_layer = layer_index;
    current_k = k;
    ExternalLayerSummary layer{.k = k};
    writer.begin_layer(k, summary.document_count);
    LayerEmitter emitter(writer, sequences, options.frequency_thresholds);

    if (seeds::can_encode_k(k)) {
      std::vector<std::filesystem::path> runs;
      const auto spill = [&] {
        if (runs.size() >= max_run_files) {
          throw std::runtime_error("too many sorted runs for k=" + std::to_string(k) +
                                   "; increase --memory-gb");
        }
        runs.push_back(scratch.path() /
                       ("k" + std::to_string(k) + ".run" + std::to_string(runs.size())));
        const auto entries = static_cast<std::uint64_t>(buffer.size());
        report(ExternalBuildStage::SpillRun, 0, entries, runs.size() - 1U);
        spill_run(buffer, options.thread_count, runs.back());
        report(ExternalBuildStage::SpillRun, entries, entries, runs.size() - 1U);
      };

      std::uint64_t bases_done = 0;
      report(ExternalBuildStage::CollectKmers, 0, total_bases);
      std::size_t record_index = 0;
      io::read_sequence_chunks(
          sequence_path, external.max_records_per_chunk, external.max_bases_per_chunk,
          [&](std::span<const io::FastaRecord> records) {
            for (const auto& record : records) {
              if (record_index >= sequences.size() ||
                  sequences[record_index].length != record.sequence.size() ||
                  sequences[record_index].name != record.name) {
                throw std::runtime_error("reference file changed while the index was being built");
              }
              const auto record_id = static_cast<std::uint32_t>(record_index);
              std::uint64_t since_report = 0;
              seeds::visit_kmers(record.sequence, k, true,
                                 [&](EncodedSeed value, Position position, Strand strand) {
                                   if (buffer.size() == capacity) {
                                     spill();
                                   }
                                   if (++since_report == progress_interval_items) {
                                     report(ExternalBuildStage::CollectKmers,
                                            bases_done + position, total_bases);
                                     since_report = 0;
                                   }
                                   buffer.push_back(Entry{
                                       .value = value,
                                       .record = record_id,
                                       .position_strand = static_cast<std::uint32_t>(
                                           (position << 1U) | static_cast<Position>(strand)),
                                   });
                                   ++layer.occurrences;
                                 });
              ++record_index;
              bases_done += record.sequence.size();
              report(ExternalBuildStage::CollectKmers, bases_done, total_bases);
            }
          });
      if (record_index != sequences.size()) {
        throw std::runtime_error("reference file changed while the index was being built");
      }

      // The final buffer is merged from memory instead of being spilled.
      const auto bounds = sort_slices(buffer, options.thread_count);
      std::vector<Cursor> cursors;
      cursors.reserve(runs.size() + bounds.size());
      const auto reader_entries = std::clamp<std::size_t>(
          capacity / 8U / std::max<std::size_t>(1, runs.size()), std::size_t{4096},
          std::size_t{1} << 20U);
      for (const auto& run : runs) {
        cursors.emplace_back(open_file(run, "rb"), reader_entries);
      }
      for (std::size_t i = 0; i + 1U < bounds.size(); ++i) {
        cursors.emplace_back(buffer.data() + bounds[i], buffer.data() + bounds[i + 1U]);
      }
      const auto occurrences = layer.occurrences;
      std::uint64_t merged = 0;
      report(ExternalBuildStage::MergeRuns, 0, occurrences);
      merge_cursors(cursors, [&](const Entry& entry) {
        emitter.add(entry);
        if ((++merged & (progress_interval_items - 1U)) == 0) {
          report(ExternalBuildStage::MergeRuns, merged, occurrences);
        }
      });
      emitter.finish();
      report(ExternalBuildStage::MergeRuns, occurrences, occurrences);
      cursors.clear();
      buffer.clear();
      for (const auto& run : runs) {
        std::error_code ignored;
        std::filesystem::remove(run, ignored);
      }
      layer.spilled_runs = runs.size();
    }

    writer.end_layer();
    layer.distinct_seeds = emitter.distinct_seeds();
    summary.layers.push_back(layer);
  }

  std::vector<Entry>().swap(buffer);
  writer.finish();
  return summary;
}

} // namespace aims::build
