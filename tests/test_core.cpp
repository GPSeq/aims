#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <vector>

#include "aims/build/external_index_builder.hpp"
#include "aims/build/index_builder.hpp"
#include "aims/codecs/delta_varint.hpp"
#include "aims/codecs/posting_block_codec.hpp"
#include "aims/instrumentation/metrics.hpp"
#include "aims/io/fasta.hpp"
#include "aims/query/candidate_accumulator.hpp"
#include "aims/query/kmer_search.hpp"
#include "aims/query/query_planner.hpp"
#include "aims/seeds/dna.hpp"
#include "aims/seeds/kmer_generator.hpp"
#include "aims/serialization/index_format.hpp"

namespace {

[[noreturn]] void check_failed(const char* expression, const char* file, int line) {
  std::cerr << file << ':' << line << ": check failed: " << expression << '\n';
  std::abort();
}

#define CHECK(condition) \
  ((condition) ? static_cast<void>(0) : check_failed(#condition, __FILE__, __LINE__))

void test_dna_encoding_and_canonicalization() {
  using namespace aims::seeds;
  CHECK(encode_base('A') == 0);
  CHECK(encode_base('c') == 1);
  CHECK(!encode_base('N').has_value());
  CHECK(reverse_complement("ACGTN") == "NACGT");

  const auto fwd = forward_kmer("ACG");
  const auto rc = reverse_complement_kmer("CGT");
  CHECK(fwd == rc);
  CHECK(canonical_kmer("CGT").value == fwd);
}

void test_kmer_generation_splits_ambiguous_runs() {
  aims::seeds::KmerGenerator generator;
  const auto seeds = generator.generate(aims::SequenceView{
      .bases = "AACNAAA",
      .document_id = 7,
      .sequence_id = 9,
      .name = "q",
  }, aims::seeds::SeedGenerationParams{
      .family = aims::SeedFamily::Kmer,
      .k = 3,
      .canonical = true,
  });
  CHECK(seeds.size() == 2);
  CHECK(seeds[0].position == 0);
  CHECK(seeds[1].position == 4);
}

void test_fastq_reader() {
  const auto path = std::filesystem::temp_directory_path() / "aims_fastq_reader.fastq";
  {
    std::ofstream out(path);
    out << "@q0\nAACCGGTT\n+\nFFFFFFFF\n@q1\nTTTT\n+\nIIII\n";
  }
  const auto records = aims::io::read_sequences(path);
  std::filesystem::remove(path);
  CHECK(records.size() == 2);
  CHECK(records[0].name == "q0");
  CHECK(records[0].sequence == "AACCGGTT");
  CHECK(records[1].sequence_id == 1);
}

void test_crlf_sequence_reader() {
  const auto path = std::filesystem::temp_directory_path() / "aims_crlf_reader.fa";
  {
    std::ofstream out(path, std::ios::binary);
    out << ">q0\r\nAACCGG\r\nTT\r\n";
  }
  const auto records = aims::io::read_sequences(path);
  std::filesystem::remove(path);
  CHECK(records.size() == 1);
  CHECK(records[0].name == "q0");
  CHECK(records[0].sequence == "AACCGGTT");
}

void test_chunked_sequence_reader_and_streaming_index_build() {
  const auto path = std::filesystem::temp_directory_path() / "aims_chunked_reader.fa";
  {
    std::ofstream out(path);
    out << ">r0\nAACCGGTT\n>r1\nTTTTAACC\n>r2\nCCCCGGGG\n";
  }

  std::vector<std::size_t> chunk_sizes;
  std::vector<std::string> names;
  aims::io::read_sequence_chunks(path, 2, [&](std::span<const aims::io::FastaRecord> chunk) {
    chunk_sizes.push_back(chunk.size());
    for (const auto& record : chunk) {
      names.push_back(record.name);
      CHECK(record.sequence_id == names.size() - 1);
      CHECK(record.document_id == names.size() - 1);
    }
  });
  CHECK((chunk_sizes == std::vector<std::size_t>{2, 1}));
  CHECK((names == std::vector<std::string>{"r0", "r1", "r2"}));

  const std::vector<std::uint16_t> k_values = {4, 5};
  const auto streamed = aims::build::build_kmer_exact_from_sequence_file(path, k_values, {}, 2);
  const auto records = aims::io::read_sequences(path);
  const auto in_memory = aims::build::build_kmer_exact(records, k_values);
  std::filesystem::remove(path);

  CHECK(streamed.document_count == in_memory.document_count);
  CHECK(streamed.sequences.size() == in_memory.sequences.size());
  CHECK(streamed.layers.size() == in_memory.layers.size());
  for (std::size_t layer_index = 0; layer_index < streamed.layers.size(); ++layer_index) {
    const auto& streamed_layer = streamed.layers[layer_index];
    const auto& in_memory_layer = in_memory.layers[layer_index];
    CHECK(streamed_layer.k == in_memory_layer.k);
    CHECK(streamed_layer.dictionary.size() == in_memory_layer.dictionary.size());
    CHECK(streamed_layer.postings.size() == in_memory_layer.postings.size());
    const auto streamed_keys = streamed_layer.dictionary.keys();
    const auto in_memory_keys = in_memory_layer.dictionary.keys();
    for (std::size_t seed_index = 0; seed_index < streamed_keys.size(); ++seed_index) {
      CHECK(streamed_keys[seed_index] == in_memory_keys[seed_index]);
      CHECK(streamed_layer.dictionary.metadata(seed_index).document_frequency ==
             in_memory_layer.dictionary.metadata(seed_index).document_frequency);
      CHECK(streamed_layer.dictionary.metadata(seed_index).collection_frequency ==
             in_memory_layer.dictionary.metadata(seed_index).collection_frequency);
      CHECK(streamed_layer.postings.fetch(seed_index).size() ==
             in_memory_layer.postings.fetch(seed_index).size());
    }
  }
}

std::vector<std::uint8_t> read_all_bytes(const std::filesystem::path& path) {
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

void test_external_build_matches_in_memory_writer() {
  const auto dir = std::filesystem::temp_directory_path() / "aims_external_build_test";
  std::filesystem::remove_all(dir);
  std::filesystem::create_directories(dir);
  const auto fasta = dir / "refs.fa";
  {
    std::mt19937_64 rng(1234);
    const char alphabet[] = {'A', 'C', 'G', 'T', 'a', 'N'};
    std::ofstream out(fasta);
    for (int r = 0; r < 6; ++r) {
      out << ">rec" << r << " description\n";
      const auto length = 500 + static_cast<int>(rng() % 3000);
      for (int i = 0; i < length; ++i) {
        // Mostly ACGT with occasional soft-masked and ambiguous bases; a low-entropy stretch
        // makes some seeds repeat across runs.
        const auto pick = rng() % 100;
        char base = alphabet[rng() % 4];
        if (pick < 3) {
          base = alphabet[4];
        } else if (pick < 4) {
          base = alphabet[5];
        } else if (i > 200 && i < 400) {
          base = "ACG"[i % 3];
        }
        out << base;
        if (i % 60 == 59) {
          out << '\n';
        }
      }
      out << '\n';
    }
  }

  const std::vector<std::uint16_t> k_values = {1, 5, 16, 31, 32};
  aims::build::KmerBuildOptions options;
  options.frequency_thresholds = {.rare_max = 1, .medium_max = 4, .hot_max = 20};
  const aims::build::ExternalBuildProvenance provenance{
      .source_uri = "refs.fa", .source_checksum = "x", .build_command = "test"};

  auto expected = aims::build::build_kmer_exact(aims::io::read_sequences(fasta), k_values, options);
  expected.source_uri = provenance.source_uri;
  expected.source_checksum = provenance.source_checksum;
  expected.build_command = provenance.build_command;
  const auto expected_path = dir / "expected.aims";
  aims::serialization::write_kmer_exact_index(expected_path, expected);
  const auto expected_bytes = read_all_bytes(expected_path);

  std::vector<std::uint32_t> thread_counts = {1};
#ifdef AIMS_HAS_OPENMP
  thread_counts.push_back(4);
#endif
  for (const auto threads : thread_counts) {
    for (const std::uint64_t budget : {std::uint64_t{16} << 10U, std::uint64_t{64} << 20U}) {
      options.thread_count = threads;
      aims::build::ExternalBuildOptions external;
      external.memory_budget_bytes = budget;
      external.max_bases_per_chunk = 4000;
      const auto actual_path = dir / "actual.aims";
      const auto summary = aims::build::build_kmer_exact_index_file(
          fasta, actual_path, k_values, options, external, provenance);
      CHECK(summary.layers.size() == k_values.size());
      CHECK(summary.document_count == expected.document_count);
      for (std::size_t i = 0; i < k_values.size(); ++i) {
        CHECK(summary.layers[i].distinct_seeds == expected.layers[i].dictionary.size());
        CHECK((budget > (std::uint64_t{1} << 20U)) == (summary.layers[i].spilled_runs == 0));
      }
      CHECK(read_all_bytes(actual_path) == expected_bytes);
      const auto loaded = aims::serialization::read_kmer_exact_index(actual_path);
      CHECK(loaded.layers.size() == k_values.size());
      std::filesystem::remove(actual_path);
    }
  }
  // Only the inputs and the reference index remain: no runs or staging files leak.
  std::size_t leftover = 0;
  for ([[maybe_unused]] const auto& entry : std::filesystem::directory_iterator(dir)) {
    ++leftover;
  }
  CHECK(leftover == 2);

  std::vector<std::size_t> chunk_sizes;
  aims::io::read_sequence_chunks(fasta, 1024, 4000,
                                 [&](std::span<const aims::io::FastaRecord> chunk) {
                                   chunk_sizes.push_back(chunk.size());
                                 });
  CHECK(chunk_sizes.size() > 1);
  std::filesystem::remove_all(dir);
}

void test_fixed_k_index_and_lookup() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AACCGGTT", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "AACCAA", .document_id = 1, .sequence_id = 1},
  };
  const auto index = aims::build::build_fixed_k_exact(records, 4);
  const auto key = aims::SeedKey{
      .value = aims::seeds::canonical_kmer("AACC").value,
      .family = aims::SeedFamily::Kmer,
      .k = 4,
  };
  const auto id = index.dictionary.id(key);
  CHECK(id.has_value());
  CHECK(index.dictionary.metadata(*id).document_frequency == 2);
  CHECK(index.postings.fetch(*id).size() == 3);
}

void test_configurable_frequency_classes() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AAAAACCCCC", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "AAAAAGGGGG", .document_id = 1, .sequence_id = 1},
  };
  const auto index = aims::build::build_fixed_k_exact(
      records, 5, aims::build::KmerBuildOptions{
                      .frequency_thresholds = aims::build::FrequencyThresholds{
                          .rare_max = 0,
                          .medium_max = 1,
                          .hot_max = 2,
                      },
                  });
  const auto key = aims::SeedKey{
      .value = aims::seeds::canonical_kmer("AAAAA").value,
      .family = aims::SeedFamily::Kmer,
      .k = 5,
  };
  const auto id = index.dictionary.id(key);
  CHECK(id.has_value());
  CHECK(index.dictionary.metadata(*id).collection_frequency == 2);
  CHECK(index.dictionary.metadata(*id).frequency_class == aims::FrequencyClass::Hot);
}

void test_planner_and_accumulator_metrics() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AACCGGTT", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "TTTTGGTT", .document_id = 1, .sequence_id = 1},
  };
  const auto index = aims::build::build_fixed_k_exact(records, 4);
  aims::seeds::KmerGenerator generator;
  auto generated = generator.generate(aims::SequenceView{
      .bases = "AACCGGTT",
      .document_id = 0,
      .sequence_id = 0,
      .name = "q",
  }, aims::seeds::SeedGenerationParams{
      .family = aims::SeedFamily::Kmer,
      .k = 4,
      .canonical = true,
  });

  aims::query::QueryPlanner planner;
  const auto plan = planner.plan(std::move(generated), index.dictionary, index.document_count);
  CHECK(plan.seeds_generated == 5);
  CHECK(!plan.seeds.empty());
  CHECK(plan.seeds.front().skip_reason.empty());

  aims::instrumentation::QueryMetrics metrics;
  aims::query::CandidateAccumulator accumulator;
  for (const auto& planned : plan.seeds) {
    if (!planned.skip_reason.empty()) {
      continue;
    }
    const auto id = index.dictionary.id(planned.occurrence.key);
    CHECK(id.has_value());
    accumulator.add_postings(index.postings.fetch(*id), planned.information, metrics);
  }
  CHECK(metrics.postings_decoded > 0);
  CHECK(metrics.exact_bytes_read > 0);
  CHECK(accumulator.candidate_count() >= 2);
  const auto top = accumulator.top_k(1);
  CHECK(top.size() == 1);
  CHECK(top[0].supporting_seeds >= 1);
}

void test_metrics_serialization_schema_fields() {
  aims::instrumentation::QueryMetrics metrics;
  metrics.query_id = "q0";
  metrics.plan_label = "family=kmer;k=4";
  metrics.seeds_generated = 3;
  metrics.elapsed = std::chrono::nanoseconds{42};

  std::ostringstream header;
  aims::instrumentation::write_query_metrics_tsv_header(header);
  CHECK(header.str().find("postings_decoded") != std::string::npos);
  CHECK(header.str().find("exact_bytes_read") != std::string::npos);
  CHECK(header.str().find("seeds_skipped_frequency_class") != std::string::npos);
  CHECK(header.str().find("seeds_doc_only_hot") != std::string::npos);
  CHECK(header.str().find("topk_results") != std::string::npos);

  std::ostringstream json;
  aims::instrumentation::write_query_metrics_jsonl(json, metrics);
  CHECK(json.str().find("\"comparison_stage\":\"exact_retrieval\"") != std::string::npos);
  CHECK(json.str().find("\"seeds_skipped_frequency_class\":") != std::string::npos);
  CHECK(json.str().find("\"seeds_doc_only_hot\":") != std::string::npos);
  CHECK(json.str().find("\"per_k_metrics\":") != std::string::npos);
  CHECK(json.str().find("\"topk_results\":") != std::string::npos);
  CHECK(json.str().find("\"elapsed_ns\":42") != std::string::npos);
}

void test_fixed_k_index_binary_round_trip() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AACCGGTT", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "TTTTAACC", .document_id = 1, .sequence_id = 1},
  };
  const auto index = aims::build::build_fixed_k_exact(records, 4);
  const auto path = std::filesystem::temp_directory_path() / "aims_fixed_k_exact_roundtrip.aims";
  aims::serialization::write_fixed_k_exact_index(path, index);
  const auto loaded = aims::serialization::read_fixed_k_exact_index(path);
  std::filesystem::remove(path);

  CHECK(loaded.k == index.k);
  CHECK(loaded.document_count == index.document_count);
  CHECK(loaded.dictionary.size() == index.dictionary.size());
  CHECK(loaded.postings.size() == index.postings.size());

  const auto key = aims::SeedKey{
      .value = aims::seeds::canonical_kmer("AACC").value,
      .family = aims::SeedFamily::Kmer,
      .k = 4,
  };
  const auto original_id = index.dictionary.id(key);
  const auto loaded_id = loaded.dictionary.id(key);
  CHECK(original_id.has_value());
  CHECK(loaded_id.has_value());
  CHECK(index.postings.fetch(*original_id).size() == loaded.postings.fetch(*loaded_id).size());
}

void test_multi_k_index_binary_round_trip() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "chrA", .sequence = "AACCGGTTAACCGGTT", .document_id = 0, .sequence_id = 0},
      {.name = "chrB", .sequence = "GGGGAAAACCCCTTTT", .document_id = 1, .sequence_id = 1},
  };
  const std::vector<std::uint16_t> k_values = {4, 6};
  const auto index = aims::build::build_kmer_exact(records, k_values);
  auto metadata_index = index;
  metadata_index.source_uri = "refs.fa";
  metadata_index.source_checksum = "fnv1a64:test";
  metadata_index.build_command = "aims_build --ref refs.fa";
  const auto path = std::filesystem::temp_directory_path() / "aims_kmer_exact_roundtrip.aims";
  aims::serialization::write_kmer_exact_index(path, metadata_index);
  const auto loaded = aims::serialization::read_kmer_exact_index(path);
  std::filesystem::remove(path);

  CHECK(loaded.document_count == 2);
  CHECK(loaded.source_uri == "refs.fa");
  CHECK(loaded.source_checksum == "fnv1a64:test");
  CHECK(loaded.sequences.size() == 2);
  CHECK(loaded.sequences[0].name == "chrA");
  CHECK(loaded.layers.size() == 2);
  CHECK(loaded.layers[0].k == 4);
  CHECK(loaded.layers[1].k == 6);
  CHECK(loaded.layers[0].dictionary.size() > 0);
  CHECK(loaded.layers[1].dictionary.size() > 0);
}

void test_mmap_index_reader_with_cache() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "chrA", .sequence = "AACCGGTTAACCGGTT", .document_id = 0, .sequence_id = 0},
      {.name = "chrB", .sequence = "GGGGAAAACCCCTTTT", .document_id = 1, .sequence_id = 1},
  };
  const std::vector<std::uint16_t> k_values = {4, 6};
  const auto index = aims::build::build_kmer_exact(records, k_values);
  const auto path = std::filesystem::temp_directory_path() / "aims_kmer_exact_mmap.aims";
  aims::serialization::write_kmer_exact_index(path, index);
  const auto loaded = aims::serialization::read_kmer_exact_index_mmap(path, 2);
  std::filesystem::remove(path);

  const auto query = aims::io::FastaRecord{
      .name = "q",
      .sequence = "AACCGGTT",
      .document_id = 0,
      .sequence_id = 0,
  };
  const auto metrics = aims::query::search_kmer_exact(
      loaded, query, aims::query::KmerSearchOptions{.topk = 2});
  CHECK(metrics.seeds_queried > 0);
  CHECK(!metrics.topk_results.empty());
  CHECK(metrics.exact_bytes_read > 0);
}

void test_posting_store_copy_rebinds_owned_blocks() {
  aims::index::PostingStore copied;
  aims::SeedId copied_seed_id = 0;
  std::uint64_t expected_count = 0;
  {
    const std::vector<aims::io::FastaRecord> records = {
        {.name = "r0", .sequence = "AACCGGTT", .document_id = 0, .sequence_id = 0},
    };
    const auto index = aims::build::build_fixed_k_exact(records, 4);
    const auto key = aims::SeedKey{
        .value = aims::seeds::canonical_kmer("AACC").value,
        .family = aims::SeedFamily::Kmer,
        .k = 4,
    };
    const auto seed_id = index.dictionary.id(key);
    CHECK(seed_id.has_value());
    copied_seed_id = *seed_id;
    expected_count = index.postings.fetch(*seed_id).size();
    index.postings.set_cache_limit(1);
    static_cast<void>(index.postings.fetch(*seed_id));
    copied = index.postings;
  }
  CHECK(copied.fetch(copied_seed_id).size() == expected_count);
}

void test_mmap_index_can_be_reserialized() {
  const std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AACCGGTTAACC", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "TTTTAACCGGTT", .document_id = 1, .sequence_id = 1},
  };
  const std::vector<std::uint16_t> k_values = {4, 6};
  const auto original = aims::build::build_kmer_exact(records, k_values);
  const auto source_path =
      std::filesystem::temp_directory_path() / "aims_mmap_reserialize_source.aims";
  const auto copy_path =
      std::filesystem::temp_directory_path() / "aims_mmap_reserialize_copy.aims";
  aims::serialization::write_kmer_exact_index(source_path, original);
  aims::build::KmerExactIndex mapped_copy;
  {
    const auto mapped = aims::serialization::read_kmer_exact_index_mmap(source_path, 1);
    mapped_copy = mapped;
  }
  std::filesystem::remove(source_path);
  aims::serialization::write_kmer_exact_index(copy_path, mapped_copy);
  const auto copied = aims::serialization::read_kmer_exact_index(copy_path);
  std::filesystem::remove(copy_path);

  CHECK(copied.layers.size() == original.layers.size());
  for (std::size_t layer = 0; layer < original.layers.size(); ++layer) {
    CHECK(copied.layers[layer].postings.size() == original.layers[layer].postings.size());
    for (aims::SeedId seed = 0; seed < original.layers[layer].postings.size(); ++seed) {
      const auto copied_view = copied.layers[layer].postings.fetch(seed);
      const auto original_view = original.layers[layer].postings.fetch(seed);
      const auto copied_postings = copied_view.span();
      const auto original_postings = original_view.span();
      CHECK(copied_postings.size() == original_postings.size());
      CHECK(std::equal(copied_postings.begin(), copied_postings.end(),
                       original_postings.begin()));
    }
  }
}

void test_search_reports_query_relative_strand() {
  const std::vector<aims::io::FastaRecord> records = {
      {.name = "forward", .sequence = "AACCGTAA", .document_id = 0, .sequence_id = 0},
      {.name = "reverse", .sequence = "TTACGGTT", .document_id = 1, .sequence_id = 1},
  };
  const std::vector<std::uint16_t> k_values = {5};
  const auto index = aims::build::build_kmer_exact(records, k_values);
  const auto query = aims::io::FastaRecord{
      .name = "q", .sequence = "CCGTA", .document_id = 0, .sequence_id = 0};
  const auto metrics = aims::query::search_kmer_exact(
      index, query, aims::query::KmerSearchOptions{.topk = 2});

  CHECK(metrics.topk_results.size() == 2);
  CHECK(metrics.topk_results[0].document_id == 0);
  CHECK(metrics.topk_results[0].strand == aims::Strand::Forward);
  CHECK(metrics.topk_results[1].document_id == 1);
  CHECK(metrics.topk_results[1].strand == aims::Strand::Reverse);
}

void test_posting_budget_is_cache_state_independent() {
  const std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AACCGGTTAACCGGTT", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "TTTTAACCGGTTAAAA", .document_id = 1, .sequence_id = 1},
  };
  const std::vector<std::uint16_t> k_values = {4};
  const auto index = aims::build::build_kmer_exact(records, k_values);
  index.layers.front().postings.set_cache_limit(64);
  const auto query = aims::io::FastaRecord{
      .name = "q", .sequence = "AACCGGTT", .document_id = 0, .sequence_id = 0};
  const auto options = aims::query::KmerSearchOptions{.topk = 3, .max_postings = 10};
  const auto cold = aims::query::search_kmer_exact(index, query, options);
  const auto warm = aims::query::search_kmer_exact(index, query, options);

  CHECK(cold.seeds_queried == warm.seeds_queried);
  CHECK(cold.seeds_skipped_budget == warm.seeds_skipped_budget);
  CHECK(cold.topk_results.size() == warm.topk_results.size());
  for (std::size_t i = 0; i < cold.topk_results.size(); ++i) {
    CHECK(cold.topk_results[i].document_id == warm.topk_results[i].document_id);
    CHECK(cold.topk_results[i].sequence_id == warm.topk_results[i].sequence_id);
    CHECK(cold.topk_results[i].strand == warm.topk_results[i].strand);
    CHECK(cold.topk_results[i].supporting_seeds == warm.topk_results[i].supporting_seeds);
    CHECK(cold.topk_results[i].score == warm.topk_results[i].score);
  }
}

void test_byte_bounded_cache_and_single_flight_decode() {
  const std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AAAAAAAAAACCCCCCCCCC", .document_id = 0, .sequence_id = 0},
  };
  const auto index = aims::build::build_fixed_k_exact(records, 3);
  const auto key = aims::SeedKey{
      .value = aims::seeds::canonical_kmer("AAA").value,
      .family = aims::SeedFamily::Kmer,
      .k = 3,
  };
  const auto seed_id = index.dictionary.id(key);
  CHECK(seed_id.has_value());
  const auto posting_count = index.postings.posting_count(*seed_id);

  index.postings.set_cache_limit(0);
  index.postings.set_cache_byte_limit(1);
  index.postings.clear_cache();
  const auto too_small_first = index.postings.visit_postings(*seed_id, [](const auto&) {});
  const auto too_small_second = index.postings.visit_postings(*seed_id, [](const auto&) {});
  CHECK(too_small_first.postings_decoded == posting_count);
  CHECK(too_small_second.postings_decoded == posting_count);

  index.postings.set_cache_byte_limit(1U << 20U);
  index.postings.clear_cache();
  std::vector<std::future<aims::index::PostingStore::ReadStats>> futures;
  for (std::size_t worker = 0; worker < 8; ++worker) {
    futures.push_back(std::async(std::launch::async, [&] {
      return index.postings.visit_postings(*seed_id, [](const auto&) {});
    }));
  }
  std::uint64_t total_decoded = 0;
  for (auto& future : futures) {
    total_decoded += future.get().postings_decoded;
  }
  CHECK(total_decoded == posting_count);

  index.postings.set_cache_byte_limit(0);
  const auto disabled_first = index.postings.visit_postings(*seed_id, [](const auto&) {});
  const auto disabled_second = index.postings.visit_postings(*seed_id, [](const auto&) {});
  CHECK(disabled_first.postings_decoded == posting_count);
  CHECK(disabled_second.postings_decoded == posting_count);
}

void test_positional_diagonal_scoring_prefers_consistent_evidence() {
  aims::instrumentation::QueryMetrics metrics;
  aims::query::CandidateAccumulator accumulator;
  for (aims::Position query_position = 0; query_position < 3; ++query_position) {
    accumulator.add_positional_posting(aims::index::Posting{
                                           .document_id = 0,
                                           .sequence_id = 0,
                                           .position = 10 + query_position * 20,
                                           .strand = aims::Strand::Forward,
                                       },
                                       query_position, 5, 1.0, metrics);
    accumulator.add_positional_posting(aims::index::Posting{
                                           .document_id = 1,
                                           .sequence_id = 1,
                                           .position = 100 + query_position,
                                           .strand = aims::Strand::Forward,
                                       },
                                       query_position, 5, 1.0, metrics);
  }
  const auto top = accumulator.top_k(2);
  CHECK(top.size() == 2);
  CHECK(top[0].document_id == 1);
  CHECK(top[0].supporting_seeds == 3);
  CHECK(top[0].score == 3.0);
  CHECK(top[1].document_id == 0);
  CHECK(top[1].supporting_seeds == 1);
}

void test_randomized_lookup_against_naive_map() {
  std::mt19937 rng(7);
  constexpr char bases[] = {'A', 'C', 'G', 'T'};
  std::vector<aims::io::FastaRecord> records;
  for (std::uint32_t i = 0; i < 8; ++i) {
    std::string sequence;
    for (std::uint32_t j = 0; j < 40; ++j) {
      sequence.push_back(bases[rng() % 4]);
    }
    records.push_back(aims::io::FastaRecord{
        .name = "random_" + std::to_string(i),
        .sequence = sequence,
        .document_id = i,
        .sequence_id = i,
    });
  }

  constexpr std::uint16_t k = 5;
  const auto index = aims::build::build_fixed_k_exact(records, k);
  std::map<aims::SeedKey, std::uint64_t> naive_counts;
  aims::seeds::KmerGenerator generator;
  for (const auto& record : records) {
    const auto seeds = generator.generate(aims::SequenceView{
        .bases = record.sequence,
        .document_id = record.document_id,
        .sequence_id = record.sequence_id,
        .name = record.name,
    }, aims::seeds::SeedGenerationParams{
        .family = aims::SeedFamily::Kmer,
        .k = k,
        .canonical = true,
    });
    for (const auto& seed : seeds) {
      ++naive_counts[seed.key];
    }
  }

  CHECK(index.dictionary.size() == naive_counts.size());
  for (const auto& [key, count] : naive_counts) {
    const auto id = index.dictionary.id(key);
    CHECK(id.has_value());
    CHECK(index.postings.fetch(*id).size() == count);
    CHECK(index.dictionary.metadata(*id).collection_frequency == count);
  }
}

void test_corrupt_index_checksum_is_rejected() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AACCGGTT", .document_id = 0, .sequence_id = 0},
  };
  const std::vector<std::uint16_t> k_values = {4};
  const auto index = aims::build::build_kmer_exact(records, k_values);
  const auto path = std::filesystem::temp_directory_path() / "aims_corrupt_checksum.aims";
  aims::serialization::write_kmer_exact_index(path, index);

  {
    std::fstream file(path, std::ios::binary | std::ios::in | std::ios::out);
    CHECK(file);
    file.seekg(-1, std::ios::end);
    char byte = 0;
    file.read(&byte, 1);
    file.seekp(-1, std::ios::end);
    byte = static_cast<char>(byte ^ 0x7f);
    file.write(&byte, 1);
  }

  bool rejected = false;
  try {
    static_cast<void>(aims::serialization::read_kmer_exact_index(path));
  } catch (const std::exception&) {
    rejected = true;
  }
  std::filesystem::remove(path);
  CHECK(rejected);
}

void test_delta_varint_codec_round_trip() {
  const std::vector<std::uint64_t> values = {3, 5, 5, 20, 1024, 65536};
  aims::codecs::DeltaVarintCodec codec;
  const auto encoded = codec.encode(values);
  aims::codecs::DecodeMetrics metrics;
  const auto decoded = codec.decode(encoded, metrics);
  CHECK(decoded == values);
  CHECK(metrics.bytes_read == encoded.size());
  CHECK(metrics.values_decoded == values.size());
  CHECK(encoded.size() < values.size() * sizeof(std::uint64_t));
}

void test_posting_block_codec_round_trip() {
  const std::vector<aims::index::Posting> postings = {
      {.document_id = 0, .sequence_id = 0, .position = 3, .strand = aims::Strand::Forward},
      {.document_id = 0, .sequence_id = 0, .position = 8, .strand = aims::Strand::Reverse},
      {.document_id = 0, .sequence_id = 1, .position = 2, .strand = aims::Strand::Forward},
      {.document_id = 2, .sequence_id = 3, .position = 1, .strand = aims::Strand::Reverse},
  };
  aims::codecs::PostingBlockCodec codec;
  const auto encoded = codec.encode(postings);
  const auto decoded = codec.decode(encoded, postings.size());
  CHECK(decoded == postings);
  CHECK(encoded.size() < postings.size() * sizeof(aims::index::Posting));
}

void test_posting_block_codec_edge_cases() {
  const std::vector<aims::index::Posting> postings = {
      {.document_id = 7, .sequence_id = 2, .position = 0, .strand = aims::Strand::Reverse},
      {.document_id = 7, .sequence_id = 2, .position = (1ULL << 62U), .strand = aims::Strand::Forward},
      {.document_id = 7, .sequence_id = 9, .position = 5, .strand = aims::Strand::Forward},
      {.document_id = 9, .sequence_id = 9, .position = 1, .strand = aims::Strand::Reverse},
      {.document_id = 4000000000U, .sequence_id = 0xffffffffffffffffULL, .position = 3,
       .strand = aims::Strand::Forward},
  };
  aims::codecs::PostingBlockCodec codec;
  const auto encoded = codec.encode(postings);
  CHECK(codec.decode(encoded, postings.size()) == postings);

  bool rejected = false;
  try {
    const std::vector<aims::index::Posting> too_far = {
        {.document_id = 0, .sequence_id = 0, .position = (1ULL << 63U)},
    };
    static_cast<void>(codec.encode(too_far));
  } catch (const std::invalid_argument&) {
    rejected = true;
  }
  CHECK(rejected);
}

void test_builder_sorts_postings_when_document_ids_are_out_of_record_order() {
  const std::vector<aims::io::FastaRecord> records = {
      {.name = "late", .sequence = "ACGTACGT", .document_id = 5, .sequence_id = 5},
      {.name = "early", .sequence = "ACGTTTTT", .document_id = 1, .sequence_id = 1},
  };
  const auto index = aims::build::build_fixed_k_exact(records, 4);
  const auto key = aims::SeedKey{
      .value = aims::seeds::canonical_kmer("ACGT").value,
      .family = aims::SeedFamily::Kmer,
      .k = 4,
  };
  const auto id = index.dictionary.id(key);
  CHECK(id.has_value());
  const auto view = index.postings.fetch(*id);
  const auto postings = view.span();
  CHECK(postings.size() == 3);
  CHECK(std::is_sorted(postings.begin(), postings.end()));
  CHECK(postings.front().document_id == 1);
  CHECK(index.dictionary.metadata(*id).document_frequency == 2);
}

void test_tie_aware_rank_ignores_identifier_tie_break() {
  aims::query::CandidateAccumulator accumulator;
  aims::instrumentation::QueryMetrics metrics;
  // Documents 3, 1, 2 tie exactly; document 4 is strictly better; document 5 is worse.
  for (const aims::DocumentId doc : {3U, 1U, 2U}) {
    accumulator.add_posting({.document_id = doc, .sequence_id = doc}, 2.0, metrics);
  }
  accumulator.add_posting({.document_id = 4, .sequence_id = 4}, 5.0, metrics);
  accumulator.add_posting({.document_id = 5, .sequence_id = 5}, 1.0, metrics);

  const auto top = accumulator.top_k(2);
  CHECK(top.size() == 2);
  CHECK(top[0].document_id == 4);
  CHECK(top[1].document_id == 1);
  CHECK(accumulator.tie_aware_rank(4) == 1);
  CHECK(accumulator.tie_aware_rank(1) == 2);
  CHECK(accumulator.tie_aware_rank(3) == 2);
  CHECK(accumulator.tie_aware_rank(5) == 5);
  CHECK(accumulator.tie_aware_rank(99) == 0);
  CHECK(accumulator.candidate_count() == 5);
}

void test_accumulator_scales_past_initial_table_size() {
  aims::query::CandidateAccumulator accumulator;
  aims::instrumentation::QueryMetrics metrics;
  constexpr aims::DocumentId documents = 5000;
  for (aims::DocumentId doc = 0; doc < documents; ++doc) {
    for (aims::Position pos = 0; pos < 3; ++pos) {
      const auto strand = (doc % 2U) == 0 ? aims::Strand::Forward : aims::Strand::Reverse;
      accumulator.add_positional_posting(
          {.document_id = doc, .sequence_id = doc, .position = 100 + pos, .strand = strand},
          pos, 5, 1.0 + static_cast<double>(doc % 7U), metrics);
    }
  }
  CHECK(accumulator.candidate_count() == documents);
  CHECK(metrics.candidates_created == documents);
  const auto top = accumulator.top_k(3);
  CHECK(top.size() == 3);
  // doc % 7 == 6 scores 3 * 7.0 on one diagonal; the smallest such document id wins ties.
  CHECK(top[0].document_id == 6);
  CHECK(top[0].supporting_seeds == 3);
  CHECK(top[0].score == 21.0);
}

void test_checksum_policy_skip_still_validates_structure() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AACCGGTTACGT", .document_id = 0, .sequence_id = 0},
  };
  const std::vector<std::uint16_t> k_values = {4, 5};
  const auto index = aims::build::build_kmer_exact(records, k_values);
  const auto path = std::filesystem::temp_directory_path() / "aims_checksum_policy.aims";
  aims::serialization::write_kmer_exact_index(path, index);
  {
    std::fstream file(path, std::ios::binary | std::ios::in | std::ios::out);
    file.seekg(-1, std::ios::end);
    char byte = 0;
    file.read(&byte, 1);
    file.seekp(-1, std::ios::end);
    byte = static_cast<char>(byte ^ 0x7f);
    file.write(&byte, 1);
  }
  const auto skip = aims::serialization::ChecksumPolicy::Skip;
  const auto loaded = aims::serialization::read_kmer_exact_index_mmap(path, 0, skip);
  CHECK(loaded.layers.size() == 2);
  CHECK(aims::serialization::read_kmer_exact_index(path, skip).layers.size() == 2);

  // Truncating the payload must still be rejected without a checksum.
  const auto size = std::filesystem::file_size(path);
  std::filesystem::resize_file(path, size - 12);
  bool rejected = false;
  try {
    static_cast<void>(aims::serialization::read_kmer_exact_index_mmap(path, 0, skip));
  } catch (const std::exception&) {
    rejected = true;
  }
  std::filesystem::remove(path);
  CHECK(rejected);
}

void test_codecs_reject_out_of_range_varints() {
  std::vector<std::uint8_t> out_of_range(9, 0x80U);
  out_of_range.push_back(0x02U);

  bool delta_rejected = false;
  try {
    aims::codecs::DecodeMetrics metrics;
    aims::codecs::DeltaVarintCodec codec;
    static_cast<void>(codec.decode(out_of_range, metrics));
  } catch (const std::exception&) {
    delta_rejected = true;
  }
  CHECK(delta_rejected);

  bool posting_rejected = false;
  try {
    aims::codecs::PostingBlockCodec codec;
    static_cast<void>(codec.decode(out_of_range, 1));
  } catch (const std::exception&) {
    posting_rejected = true;
  }
  CHECK(posting_rejected);
}

void test_kmer_search_budgets_and_hot_seed_skip() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AAAAACCCCCAAAAACCCCC", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "AAAAACCCCC", .document_id = 1, .sequence_id = 1},
  };
  const std::vector<std::uint16_t> k_values = {5};
  const auto index = aims::build::build_kmer_exact(records, k_values);
  const auto query = aims::io::FastaRecord{
      .name = "q",
      .sequence = "AAAAACCCCC",
      .document_id = 0,
      .sequence_id = 0,
  };

  const auto hot_metrics = aims::query::search_kmer_exact(
      index, query, aims::query::KmerSearchOptions{.topk = 3, .hot_seed_threshold = 1});
  CHECK(hot_metrics.seeds_skipped_hot > 0);
  CHECK(hot_metrics.per_k.front().seeds_skipped_hot > 0);

  const auto doc_only_metrics = aims::query::search_kmer_exact(
      index, query, aims::query::KmerSearchOptions{
          .topk = 3,
          .hot_seed_threshold = 1,
          .hot_seed_mode = aims::query::HotSeedMode::DocOnly,
      });
  CHECK(doc_only_metrics.seeds_skipped_hot == 0);
  CHECK(doc_only_metrics.seeds_queried > 0);
  CHECK(!doc_only_metrics.topk_results.empty());

  const auto budget_metrics = aims::query::search_kmer_exact(
      index, query, aims::query::KmerSearchOptions{.topk = 3, .max_seeds = 1});
  CHECK(budget_metrics.seeds_queried == 1);
  CHECK(budget_metrics.seeds_skipped_budget > 0);
  CHECK(budget_metrics.early_stop_fired);
}

void test_kmer_search_frequency_class_hot_policy() {
  std::vector<aims::io::FastaRecord> records = {
      {.name = "r0", .sequence = "AAAAACCCCCAAAAA", .document_id = 0, .sequence_id = 0},
      {.name = "r1", .sequence = "AAAAAGGGGGAAAAA", .document_id = 1, .sequence_id = 1},
  };
  const std::vector<std::uint16_t> k_values = {5};
  const auto index = aims::build::build_kmer_exact(
      records, k_values, aims::build::KmerBuildOptions{
                             .frequency_thresholds = aims::build::FrequencyThresholds{
                                 .rare_max = 0,
                                 .medium_max = 1,
                                 .hot_max = 2,
                             },
                         });
  const auto query = aims::io::FastaRecord{
      .name = "q",
      .sequence = "AAAAACCCCC",
      .document_id = 0,
      .sequence_id = 0,
  };

  const auto skipped = aims::query::search_kmer_exact(
      index, query, aims::query::KmerSearchOptions{
                        .topk = 3,
                        .use_frequency_class_hot_policy = true,
                        .hot_seed_min_class = aims::FrequencyClass::Hot,
                    });
  CHECK(skipped.seeds_skipped_frequency_class > 0);
  CHECK(skipped.seeds_skipped_hot >= skipped.seeds_skipped_frequency_class);

  const auto doc_only = aims::query::search_kmer_exact(
      index, query, aims::query::KmerSearchOptions{
                        .topk = 3,
                        .use_frequency_class_hot_policy = true,
                        .hot_seed_min_class = aims::FrequencyClass::Hot,
                        .hot_seed_mode = aims::query::HotSeedMode::DocOnly,
                    });
  CHECK(doc_only.seeds_doc_only_hot > 0);
  CHECK(doc_only.seeds_skipped_frequency_class == 0);
  CHECK(doc_only.seeds_queried > 0);
}

} // namespace

int main() {
  test_dna_encoding_and_canonicalization();
  test_fastq_reader();
  test_crlf_sequence_reader();
  test_chunked_sequence_reader_and_streaming_index_build();
  test_external_build_matches_in_memory_writer();
  test_kmer_generation_splits_ambiguous_runs();
  test_fixed_k_index_and_lookup();
  test_configurable_frequency_classes();
  test_planner_and_accumulator_metrics();
  test_metrics_serialization_schema_fields();
  test_fixed_k_index_binary_round_trip();
  test_multi_k_index_binary_round_trip();
  test_mmap_index_reader_with_cache();
  test_posting_store_copy_rebinds_owned_blocks();
  test_mmap_index_can_be_reserialized();
  test_search_reports_query_relative_strand();
  test_posting_budget_is_cache_state_independent();
  test_byte_bounded_cache_and_single_flight_decode();
  test_positional_diagonal_scoring_prefers_consistent_evidence();
  test_randomized_lookup_against_naive_map();
  test_corrupt_index_checksum_is_rejected();
  test_posting_block_codec_edge_cases();
  test_tie_aware_rank_ignores_identifier_tie_break();
  test_accumulator_scales_past_initial_table_size();
  test_checksum_policy_skip_still_validates_structure();
  test_builder_sorts_postings_when_document_ids_are_out_of_record_order();
  test_delta_varint_codec_round_trip();
  test_posting_block_codec_round_trip();
  test_codecs_reject_out_of_range_varints();
  test_kmer_search_budgets_and_hot_seed_skip();
  test_kmer_search_frequency_class_hot_policy();
  return 0;
}
