#include "hpc_matrix/algorithms.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

using hpc_matrix::Matrix;
using Clock = std::chrono::steady_clock;

struct Options {
  std::vector<std::size_t> sizes{128, 256, 512};
  std::vector<std::size_t> threads{1, 2, 4};
  std::vector<std::string> algorithms{"naive", "ikj", "blocked", "threaded"};
  std::size_t repetitions{5};
  std::size_t block_size{64};
  std::uint32_t seed{42};
  std::string output{"results/benchmark.csv"};
};

struct Result {
  std::size_t size;
  std::string algorithm;
  std::size_t threads;
  std::size_t repetitions;
  double median_ms;
  double minimum_ms;
  double standard_deviation_ms;
  double gflops;
  double speedup;
  double checksum;
};

std::vector<std::string> split(const std::string &value) {
  std::vector<std::string> values;
  std::stringstream stream(value);
  std::string item;
  while (std::getline(stream, item, ',')) {
    if (!item.empty()) {
      values.push_back(item);
    }
  }
  if (values.empty()) {
    throw std::invalid_argument("a comma-separated option cannot be empty");
  }
  return values;
}

std::vector<std::size_t> parse_numbers(const std::string &value) {
  std::vector<std::size_t> numbers;
  for (const std::string &item : split(value)) {
    const auto number = std::stoull(item);
    if (number == 0) {
      throw std::invalid_argument("numeric options must be greater than zero");
    }
    numbers.push_back(static_cast<std::size_t>(number));
  }
  return numbers;
}

void print_help(const char *program) {
  std::cout << "HPC-Matrix benchmark\n\n"
            << "Usage:\n"
            << "  " << program << " [options]\n"
            << "  ./benchmark.sh [options]  (build and run from the project root)\n\n"
            << "Presets:\n"
            << "  --quick                 Fast smoke benchmark (128,256; 3 runs)\n"
            << "  --full                  Extended benchmark (up to 1024; 10 runs)\n\n"
            << "Options:\n"
            << "  -s, --sizes N,N         Square matrix sizes (default: 128,256,512)\n"
            << "      --size N            Alias for a single size\n"
            << "  -a, --algorithms A,A    naive,ikj,blocked,threaded\n"
            << "      --algorithm A       Alias for a single algorithm\n"
            << "  -t, --threads N,N       Thread counts (default: 1,2,4)\n"
            << "  -r, --repetitions N     Timed runs per case (default: 5)\n"
            << "  -b, --block-size N      Tile size (default: 64)\n"
            << "      --seed N            Random seed (default: 42)\n"
            << "  -o, --output PATH       CSV file (default: results/benchmark.csv)\n"
            << "      --list-algorithms   List available algorithms\n"
            << "  -h, --help              Show this message\n\n"
            << "Examples:\n"
            << "  ./benchmark.sh --quick\n"
            << "  ./benchmark.sh --size 512 --algorithm threaded --threads 1,2,4,8\n"
            << "  " << program << " -s 256,512 -r 10 -o results/run.csv\n";
}

Options parse_options(const int argc, char **argv) {
  Options options;
  for (int index = 1; index < argc; ++index) {
    const std::string argument = argv[index];
    if (argument == "--help" || argument == "-h") {
      print_help(argv[0]);
      std::exit(EXIT_SUCCESS);
    }
    if (argument == "--list-algorithms") {
      std::cout << "naive\nikj\nblocked\nthreaded\n";
      std::exit(EXIT_SUCCESS);
    }
    if (argument == "--quick") {
      options.sizes = {128, 256};
      options.threads = {1, 2, 4};
      options.repetitions = 3;
      continue;
    }
    if (argument == "--full") {
      options.sizes = {128, 256, 512, 1024};
      options.threads = {1, 2, 4, 8};
      options.repetitions = 10;
      continue;
    }
    if (index + 1 >= argc) {
      throw std::invalid_argument("missing value for " + argument);
    }
    const std::string value = argv[++index];
    if (argument == "--sizes" || argument == "--size" || argument == "-s") {
      options.sizes = parse_numbers(value);
    } else if (argument == "--algorithms" || argument == "--algorithm" ||
               argument == "-a") {
      options.algorithms = split(value);
    } else if (argument == "--threads" || argument == "-t") {
      options.threads = parse_numbers(value);
    } else if (argument == "--repetitions" || argument == "-r") {
      options.repetitions = parse_numbers(value).front();
    } else if (argument == "--block-size" || argument == "-b") {
      options.block_size = parse_numbers(value).front();
    } else if (argument == "--seed") {
      options.seed = static_cast<std::uint32_t>(std::stoul(value));
    } else if (argument == "--output" || argument == "-o") {
      options.output = value;
    } else {
      throw std::invalid_argument("unknown option: " + argument);
    }
  }
  return options;
}

bool matrices_are_close(const Matrix &actual, const Matrix &expected) {
  if (actual.rows() != expected.rows() || actual.cols() != expected.cols()) {
    return false;
  }
  for (std::size_t row = 0; row < actual.rows(); ++row) {
    for (std::size_t col = 0; col < actual.cols(); ++col) {
      const double difference = std::abs(actual(row, col) - expected(row, col));
      const double scale = std::max(1.0, std::abs(expected(row, col)));
      if (difference > 1.0e-10 * scale) {
        return false;
      }
    }
  }
  return true;
}

std::function<Matrix()> make_operation(const std::string &algorithm, const Matrix &left,
                                       const Matrix &right, const std::size_t threads,
                                       const std::size_t block_size) {
  if (algorithm == "naive") {
    return [&left, &right] { return hpc_matrix::multiply_naive(left, right); };
  }
  if (algorithm == "ikj") {
    return [&left, &right] { return hpc_matrix::multiply_ikj(left, right); };
  }
  if (algorithm == "blocked") {
    return [&left, &right, block_size] {
      return hpc_matrix::multiply_blocked(left, right, block_size);
    };
  }
  if (algorithm == "threaded") {
    return [&left, &right, threads] {
      return hpc_matrix::multiply_threaded(left, right, threads);
    };
  }
  throw std::invalid_argument("unknown algorithm: " + algorithm);
}

Result run_case(const std::size_t size, const std::string &algorithm,
                const std::size_t threads, const Options &options, const Matrix &left,
                const Matrix &right, const Matrix &reference) {
  const auto operation =
      make_operation(algorithm, left, right, threads, options.block_size);

  Matrix result = operation();
  if (!matrices_are_close(result, reference)) {
    throw std::runtime_error(algorithm + " produced an incorrect result");
  }

  std::vector<double> durations;
  durations.reserve(options.repetitions);
  for (std::size_t run = 0; run < options.repetitions; ++run) {
    const auto start = Clock::now();
    result = operation();
    const auto end = Clock::now();
    durations.push_back(std::chrono::duration<double, std::milli>(end - start).count());
  }

  std::sort(durations.begin(), durations.end());
  const std::size_t middle = durations.size() / 2;
  const double median = durations.size() % 2 == 0
                            ? (durations[middle - 1] + durations[middle]) / 2.0
                            : durations[middle];
  const double minimum = durations.front();
  const double mean = std::accumulate(durations.begin(), durations.end(), 0.0) /
                      static_cast<double>(durations.size());
  double squared_difference = 0.0;
  for (const double duration : durations) {
    const double difference = duration - mean;
    squared_difference += difference * difference;
  }
  const double deviation =
      std::sqrt(squared_difference / static_cast<double>(durations.size()));
  const double operations = 2.0 * static_cast<double>(size) *
                            static_cast<double>(size) * static_cast<double>(size);
  const double gflops = operations / (median * 1.0e6);

  return {size,      algorithm, threads, options.repetitions, median, minimum,
          deviation, gflops,    0.0,     result.checksum()};
}

void write_csv(const std::string &path, const std::vector<Result> &results) {
  const std::filesystem::path output_path(path);
  if (output_path.has_parent_path()) {
    std::filesystem::create_directories(output_path.parent_path());
  }
  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("could not open output file: " + path);
  }
  output << "size,algorithm,threads,repetitions,median_ms,min_ms,stddev_ms,"
            "gflops,speedup,checksum\n";
  output << std::setprecision(10);
  for (const Result &result : results) {
    output << result.size << ',' << result.algorithm << ',' << result.threads << ','
           << result.repetitions << ',' << result.median_ms << ',' << result.minimum_ms
           << ',' << result.standard_deviation_ms << ',' << result.gflops << ','
           << result.speedup << ',' << result.checksum << '\n';
  }
}

} // namespace

int main(int argc, char **argv) {
  try {
    const Options options = parse_options(argc, argv);
    std::vector<Result> results;
    std::map<std::size_t, double> baselines;

    std::cout << "HPC-Matrix benchmark\n"
              << "Hardware threads: " << std::thread::hardware_concurrency() << "\n\n";

    for (const std::size_t size : options.sizes) {
      Matrix left(size, size);
      Matrix right(size, size);
      left.fill_random(options.seed);
      right.fill_random(options.seed + 1);
      const Matrix reference = hpc_matrix::multiply_naive(left, right);

      for (const std::string &algorithm : options.algorithms) {
        const std::vector<std::size_t> thread_counts =
            algorithm == "threaded" ? options.threads : std::vector<std::size_t>{1};
        for (const std::size_t threads : thread_counts) {
          std::cout << "Running N=" << size << ", algorithm=" << algorithm;
          if (algorithm == "threaded") {
            std::cout << ", threads=" << threads;
          }
          std::cout << "..." << std::flush;
          Result result =
              run_case(size, algorithm, threads, options, left, right, reference);
          std::cout << " done\n";
          if (algorithm == "naive") {
            baselines[size] = result.median_ms;
          }
          results.push_back(std::move(result));
        }
      }
    }

    for (Result &result : results) {
      const auto baseline = baselines.find(result.size);
      result.speedup =
          baseline == baselines.end() ? 0.0 : baseline->second / result.median_ms;
      std::cout << std::setw(8) << result.size << "  " << std::setw(9)
                << result.algorithm << "  threads=" << std::setw(2) << result.threads
                << "  " << std::fixed << std::setprecision(3) << std::setw(10)
                << result.median_ms << " ms  " << std::setw(8) << result.gflops
                << " GFLOP/s  speedup=" << std::setprecision(2) << result.speedup
                << "x\n";
    }

    write_csv(options.output, results);
    std::cout << "\nResults written to " << options.output << '\n';
  } catch (const std::exception &error) {
    std::cerr << "error: " << error.what() << '\n';
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
