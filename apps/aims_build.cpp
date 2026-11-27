#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "aims/build/external_index_builder.hpp"
#include "aims/build/index_builder.hpp"

#ifdef _WIN32
#include <io.h>
#define AIMS_ISATTY _isatty
#define AIMS_FILENO _fileno
#else
#include <unistd.h>
#define AIMS_ISATTY isatty
#define AIMS_FILENO fileno
#endif

namespace {

using Clock = std::chrono::steady_clock;

std::string format_duration(double seconds) {
  if (seconds < 0) {
    seconds = 0;
  }
  const auto total = static_cast<std::uint64_t>(seconds + 0.5);
  std::ostringstream out;
  out << std::setfill('0');
  if (total >= 3600) {
    out << total / 3600 << ':' << std::setw(2) << (total / 60) % 60 << ':' << std::setw(2)
        << total % 60;
  } else {
    out << std::setw(2) << total / 60 << ':' << std::setw(2) << total % 60;
  }
  return out.str();
}

std::string format_bytes(double bytes) {
  const char* units[] = {"B", "KiB", "MiB", "GiB", "TiB"};
  std::size_t unit = 0;
  while (bytes >= 1024.0 && unit + 1 < std::size(units)) {
    bytes /= 1024.0;
    ++unit;
  }
  std::ostringstream out;
  out << std::fixed << std::setprecision(unit == 0 ? 0 : 2) << bytes << ' ' << units[unit];
  return out.str();
}

std::string format_count(double count, const char* suffix) {
  const char* units[] = {"", "K", "M", "G", "T"};
  std::size_t unit = 0;
  while (count >= 1000.0 && unit + 1 < std::size(units)) {
    count /= 1000.0;
    ++unit;
  }
  std::ostringstream out;
  out << std::fixed << std::setprecision(unit == 0 ? 0 : 2) << count << ' ' << units[unit]
      << suffix;
  return out.str();
}

/**
 * Step logger and progress bar on stderr. On a terminal the bar is redrawn in place (at most
 * ~10x per second); otherwise progress is logged as plain lines every 10% so logs stay readable.
 */
class ProgressReporter {
public:
  enum class Unit { Bytes, Bases, Occurrences };

  explicit ProgressReporter(bool quiet)
      : quiet_(quiet), tty_(AIMS_ISATTY(AIMS_FILENO(stderr)) != 0), start_(Clock::now()) {}

  void log(const std::string& message) {
    if (quiet_) {
      return;
    }
    clear_bar();
    std::cerr << "[aims_build " << format_duration(elapsed(start_)) << "] " << message << '\n';
  }

  // Start a numbered top-level step.
  void step(const std::string& title) {
    ++step_;
    step_start_ = Clock::now();
    log("[" + std::to_string(step_) + "/" + std::to_string(total_steps_) + "] " + title);
  }
  void end_step(const std::string& detail) {
    log("    done in " + format_duration(elapsed(step_start_)) +
        (detail.empty() ? "" : " - " + detail));
  }
  void set_total_steps(std::size_t steps) { total_steps_ = steps; }

  // Begin a progress bar for one stage.
  void begin_bar(const std::string& label, Unit unit) {
    label_ = label;
    unit_ = unit;
    bar_start_ = Clock::now();
    last_draw_ = Clock::time_point{};
    last_logged_decile_ = -1;
    bar_active_ = true;
  }

  void update(std::uint64_t done, std::uint64_t total) {
    if (quiet_ || !bar_active_) {
      return;
    }
    const bool finished = total != 0 && done >= total;
    const auto now = Clock::now();
    if (tty_) {
      if (!finished && now - last_draw_ < std::chrono::milliseconds(100)) {
        return;
      }
      last_draw_ = now;
      std::cerr << '\r' << render(done, total) << "\033[K" << std::flush;
      bar_drawn_ = true;
    } else if (total != 0 && done != 0) {
      const auto decile = static_cast<int>(10.0 * static_cast<double>(done) /
                                           static_cast<double>(total));
      if (decile > last_logged_decile_) {
        last_logged_decile_ = decile;
        std::cerr << render(done, total) << '\n';
      }
    }
    if (finished) {
      end_bar();
    }
  }

  void end_bar() {
    if (bar_drawn_) {
      std::cerr << '\n';
      bar_drawn_ = false;
    }
    bar_active_ = false;
  }

private:
  static double elapsed(Clock::time_point since) {
    return std::chrono::duration<double>(Clock::now() - since).count();
  }

  std::string amount(double value) const {
    switch (unit_) {
    case Unit::Bytes:
      return format_bytes(value);
    case Unit::Bases:
      return format_count(value, "bp");
    case Unit::Occurrences:
      return format_count(value, "");
    }
    return {};
  }

  std::string render(std::uint64_t done, std::uint64_t total) const {
    constexpr int width = 30;
    const auto seconds = elapsed(bar_start_);
    const auto rate = seconds > 0 ? static_cast<double>(done) / seconds : 0.0;
    std::ostringstream out;
    out << "    " << label_ << ' ';
    if (total != 0) {
      const auto fraction =
          std::min(1.0, static_cast<double>(done) / static_cast<double>(total));
      const auto filled = static_cast<int>(fraction * width);
      out << '[' << std::string(static_cast<std::size_t>(filled), '#')
          << std::string(static_cast<std::size_t>(width - filled), '.') << "] " << std::setw(3)
          << static_cast<int>(fraction * 100.0) << "%  " << amount(static_cast<double>(done))
          << " / " << amount(static_cast<double>(total));
      if (rate > 0 && done < total) {
        out << "  " << amount(rate) << "/s  ETA "
            << format_duration(static_cast<double>(total - done) / rate);
      } else {
        out << "  " << format_duration(seconds);
      }
    } else {
      out << amount(static_cast<double>(done)) << "  " << format_duration(seconds);
    }
    return out.str();
  }

  void clear_bar() {
    if (bar_drawn_) {
      std::cerr << "\r\033[K";
      bar_drawn_ = false;
    }
  }

  bool quiet_;
  bool tty_;
  Clock::time_point start_;
  Clock::time_point step_start_{};
  std::size_t step_{0};
  std::size_t total_steps_{0};
  std::string label_;
  Unit unit_{Unit::Bytes};
  Clock::time_point bar_start_{};
  Clock::time_point last_draw_{};
  int last_logged_decile_{-1};
  bool bar_active_{false};
  bool bar_drawn_{false};
};

constexpr std::size_t default_build_chunk_size = 1024;
constexpr double default_memory_gb = 4.0;

std::string require_arg(int argc, char** argv, const std::string& name) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (argv[i] == name) {
      return argv[i + 1];
    }
  }
  throw std::runtime_error("missing required argument: " + name);
}

bool has_flag(int argc, char** argv, const std::string& name) {
  for (int i = 1; i < argc; ++i) {
    if (argv[i] == name) {
      return true;
    }
  }
  return false;
}

void print_help(std::ostream& out) {
  out << "Usage: aims_build --ref refs.fa --out index.aims --k 15,19,23,27,31\n"
      << "Builds a checksum-validated KmerExactIndex for exact_retrieval benchmarks.\n"
      << "Options:\n"
      << "  --chunk-size records\n"
      << "      Number of input records to read and insert per build chunk (default: 1024).\n"
      << "  --frequency-thresholds rare,medium,hot\n"
      << "      Build-time cf thresholds for rare/medium/hot classes; above hot is very_hot.\n"
      << "  --threads n\n"
      << "      Number of OpenMP worker threads used to sort k-mer buffers (default: 1).\n"
      << "  --memory-gb gb\n"
      << "      Size of the k-mer sort buffer in GiB (default: 4). Layers are built one at a\n"
      << "      time; occurrences beyond the buffer are spilled to sorted runs on disk.\n"
      << "  --tmp-dir dir\n"
      << "      Directory for sorted runs and staging files (default: the output directory).\n"
      << "      Needs roughly 16 bytes per k-mer occurrence of one layer (~50 GB for hg38).\n"
      << "  --quiet\n"
      << "      Suppress step logging and progress bars; only the final summary is printed.\n";
}

std::vector<std::uint16_t> parse_k_values(const std::string& value) {
  std::set<std::uint16_t> unique;
  std::stringstream input(value);
  std::string token;
  while (std::getline(input, token, ',')) {
    if (token.empty()) {
      continue;
    }
    const auto parsed = std::stoul(token);
    if (parsed == 0 || parsed > 32) {
      throw std::runtime_error("KmerExactIndex supports 1 <= k <= 32");
    }
    unique.insert(static_cast<std::uint16_t>(parsed));
  }
  if (unique.empty()) {
    throw std::runtime_error("at least one k value is required");
  }

  return {unique.begin(), unique.end()};
}

aims::build::FrequencyThresholds parse_frequency_thresholds(const std::string& value) {
  std::vector<std::uint64_t> parsed_values;
  std::stringstream input(value);
  std::string token;
  while (std::getline(input, token, ',')) {
    if (token.empty()) {
      continue;
    }
    parsed_values.push_back(std::stoull(token));
  }
  if (parsed_values.size() != 3) {
    throw std::runtime_error("--frequency-thresholds expects exactly rare,medium,hot");
  }
  if (parsed_values[0] > parsed_values[1] || parsed_values[1] > parsed_values[2]) {
    throw std::runtime_error("--frequency-thresholds must be nondecreasing");
  }
  return aims::build::FrequencyThresholds{
      .rare_max = parsed_values[0],
      .medium_max = parsed_values[1],
      .hot_max = parsed_values[2],
  };
}

std::size_t parse_chunk_size(const std::string& value) {
  const auto parsed = std::stoull(value);
  if (parsed == 0) {
    throw std::runtime_error("--chunk-size must be greater than zero");
  }
  if (parsed > std::numeric_limits<std::size_t>::max()) {
    throw std::runtime_error("--chunk-size is too large for this platform");
  }
  return static_cast<std::size_t>(parsed);
}

std::uint32_t parse_thread_count(const std::string& value) {
  const auto parsed = std::stoull(value);
  if (parsed == 0) {
    throw std::runtime_error("--threads must be greater than zero");
  }
  if (parsed > std::numeric_limits<std::uint32_t>::max()) {
    throw std::runtime_error("--threads is too large for this platform");
  }
  return static_cast<std::uint32_t>(parsed);
}

std::uint64_t parse_memory_budget(const std::string& value) {
  std::size_t consumed = 0;
  const auto gb = std::stod(value, &consumed);
  if (consumed != value.size() || !(gb > 0.0) || gb > 1048576.0) {
    throw std::runtime_error("--memory-gb must be a positive number of GiB");
  }
  return static_cast<std::uint64_t>(gb * static_cast<double>(std::uint64_t{1} << 30U));
}

std::string command_line(int argc, char** argv) {
  std::ostringstream out;
  for (int i = 0; i < argc; ++i) {
    out << (i == 0 ? "" : " ") << argv[i];
  }
  return out.str();
}

std::string fnv1a_file_checksum(const std::filesystem::path& path,
                                const std::function<void(std::uint64_t)>& progress) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw std::runtime_error("failed to checksum file: " + path.string());
  }
  std::uint64_t done = 0;
  std::uint64_t hash = 1469598103934665603ULL;
  std::vector<char> buffer(std::size_t{1} << 22U);
  while (in) {
    in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    const auto count = static_cast<std::size_t>(in.gcount());
    for (std::size_t i = 0; i < count; ++i) {
      hash ^= static_cast<unsigned char>(buffer[i]);
      hash *= 1099511628211ULL;
    }
    done += count;
    progress(done);
  }
  if (!in.eof()) {
    throw std::runtime_error("failed while checksumming file: " + path.string());
  }
  std::ostringstream out;
  out << std::hex << std::setw(16) << std::setfill('0') << hash;
  return out.str();
}

} // namespace

int main(int argc, char** argv) {
  try {
    if (has_flag(argc, argv, "--help") || has_flag(argc, argv, "-h")) {
      print_help(std::cout);
      return 0;
    }
    const auto ref_path = std::filesystem::path(require_arg(argc, argv, "--ref"));
    const auto out_path = std::filesystem::path(require_arg(argc, argv, "--out"));
    const auto k_values = parse_k_values(require_arg(argc, argv, "--k"));
    aims::build::KmerBuildOptions build_options;
    if (has_flag(argc, argv, "--frequency-thresholds")) {
      build_options.frequency_thresholds =
          parse_frequency_thresholds(require_arg(argc, argv, "--frequency-thresholds"));
    }
    if (has_flag(argc, argv, "--threads")) {
      build_options.thread_count = parse_thread_count(require_arg(argc, argv, "--threads"));
    }
    std::size_t chunk_size = default_build_chunk_size;
    if (has_flag(argc, argv, "--chunk-size")) {
      chunk_size = parse_chunk_size(require_arg(argc, argv, "--chunk-size"));
    }
    aims::build::ExternalBuildOptions external;
    external.max_records_per_chunk = chunk_size;
    external.memory_budget_bytes = parse_memory_budget(
        has_flag(argc, argv, "--memory-gb") ? require_arg(argc, argv, "--memory-gb")
                                            : std::to_string(default_memory_gb));
    if (has_flag(argc, argv, "--tmp-dir")) {
      external.temp_dir = require_arg(argc, argv, "--tmp-dir");
      if (!std::filesystem::is_directory(external.temp_dir)) {
        throw std::runtime_error("--tmp-dir is not a directory: " + external.temp_dir.string());
      }
    }

    ProgressReporter reporter(has_flag(argc, argv, "--quiet"));
    using Unit = ProgressReporter::Unit;
    using Stage = aims::build::ExternalBuildStage;
    // Steps: checksum reference, scan reference, one per layer, finalize.
    reporter.set_total_steps(k_values.size() + 3U);

    std::ostringstream k_list;
    for (std::size_t i = 0; i < k_values.size(); ++i) {
      k_list << (i == 0 ? "" : ",") << k_values[i];
    }
    const auto reference_bytes = std::filesystem::file_size(ref_path);
    const auto scratch_dir = external.temp_dir.empty()
                                 ? (out_path.has_parent_path() ? out_path.parent_path()
                                                               : std::filesystem::path{"."})
                                 : external.temp_dir;
    reporter.log("reference: " + ref_path.string() + " (" +
                 format_bytes(static_cast<double>(reference_bytes)) + ")");
    reporter.log("output: " + out_path.string() + ", temp dir: " + scratch_dir.string());
    reporter.log("k=" + k_list.str() + ", threads=" + std::to_string(build_options.thread_count) +
                 ", sort buffer " +
                 format_bytes(static_cast<double>(external.memory_budget_bytes)) + " (" +
                 format_count(static_cast<double>(external.memory_budget_bytes / 16U),
                              " occurrences") +
                 " per run)");

    reporter.step("checksumming reference");
    reporter.begin_bar("reading", Unit::Bytes);
    const auto reference_checksum = fnv1a_file_checksum(
        ref_path, [&](std::uint64_t done) { reporter.update(done, reference_bytes); });
    reporter.end_bar();
    reporter.end_step("fnv1a64:" + reference_checksum);

    bool scan_started = false;
    std::uint64_t layer_occurrences = 0;
    std::uint64_t runs_spilled = 0;
    Clock::time_point spill_start{};
    bool finalizing = false;
    external.progress = [&](const aims::build::ExternalBuildProgress& event) {
      const auto layer_label = "k=" + std::to_string(event.k) + " (layer " +
                               std::to_string(event.layer_index + 1U) + "/" +
                               std::to_string(event.layer_count) + ")";
      switch (event.stage) {
      case Stage::ScanReference:
        if (!scan_started) {
          scan_started = true;
          reporter.step("scanning reference sequences");
          reporter.begin_bar("reading", Unit::Bases);
        }
        reporter.update(event.done, event.total);
        if (event.total != 0) {
          reporter.end_step(format_count(static_cast<double>(event.total), "bp"));
        }
        break;
      case Stage::CollectKmers:
        if (event.done == 0) {
          reporter.step("building layer " + layer_label);
          runs_spilled = 0;
          reporter.begin_bar("collecting k-mers ", Unit::Bases);
        }
        reporter.update(event.done, event.total);
        break;
      case Stage::SpillRun:
        if (event.done == 0) {
          spill_start = Clock::now();
          reporter.log("    buffer full: sorting and writing run " +
                       std::to_string(event.run_index + 1U) + " (" +
                       format_count(static_cast<double>(event.total), " occurrences") + ")");
        } else {
          ++runs_spilled;
          reporter.log("    run " + std::to_string(event.run_index + 1U) + " written in " +
                       format_duration(std::chrono::duration<double>(Clock::now() - spill_start)
                                           .count()));
        }
        break;
      case Stage::MergeRuns:
        if (event.done == 0) {
          layer_occurrences = event.total;
          reporter.end_bar();
          reporter.log("    collected " +
                       format_count(static_cast<double>(event.total), " occurrences") +
                       "; merging " + std::to_string(runs_spilled) + " run(s) + in-memory buffer");
          reporter.begin_bar("merge + encode    ", Unit::Occurrences);
        }
        reporter.update(event.done, event.total);
        break;
      case Stage::AssembleLayer:
        if (event.done == 0) {
          reporter.begin_bar("writing layer     ", Unit::Bytes);
        }
        reporter.update(event.done, event.total);
        if (event.done == event.total) {
          reporter.end_bar();
          reporter.end_step(format_count(static_cast<double>(layer_occurrences), " occurrences"));
        }
        break;
      case Stage::Checksum:
        if (!finalizing) {
          finalizing = true;
          reporter.step("finalizing index (checksum + install)");
          reporter.begin_bar("checksumming      ", Unit::Bytes);
        }
        reporter.update(event.done, event.total);
        break;
      }
    };

    const aims::build::ExternalBuildProvenance provenance{
        .source_uri = ref_path.string(),
        .source_checksum = "fnv1a64:" + reference_checksum,
        .build_command = command_line(argc, argv),
    };
    const auto summary = aims::build::build_kmer_exact_index_file(
        ref_path, out_path, k_values, build_options, external, provenance);
    reporter.end_bar();
    reporter.end_step(out_path.string() + " (" +
                      format_bytes(static_cast<double>(std::filesystem::file_size(out_path))) +
                      ")");

    std::uint64_t distinct_seeds = 0;
    for (const auto& layer : summary.layers) {
      distinct_seeds += layer.distinct_seeds;
      std::cerr << "layer k=" << layer.k << " occurrences=" << layer.occurrences
                << " distinct_seeds=" << layer.distinct_seeds
                << " spilled_runs=" << layer.spilled_runs << '\n';
    }
    std::cerr << "built KmerExactIndex comparison_stage=exact_retrieval records="
              << summary.document_count
              << " layers=" << summary.layers.size()
              << " distinct_seeds_total=" << distinct_seeds
              << " chunk_size=" << chunk_size
              << " frequency_thresholds="
              << build_options.frequency_thresholds.rare_max << ","
              << build_options.frequency_thresholds.medium_max << ","
              << build_options.frequency_thresholds.hot_max
              << " threads=" << build_options.thread_count
              << " memory_budget_bytes=" << external.memory_budget_bytes
              << " k_values=";
    std::cerr << k_list.str() << '\n';
    return 0;
  } catch (const std::exception& ex) {
    std::cerr << "aims_build: " << ex.what() << '\n';
    return 1;
  }
}
