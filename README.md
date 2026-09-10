# HPC-Matrix

[![CI](https://github.com/foschiera/HPC-Matrix/actions/workflows/ci.yml/badge.svg)](https://github.com/foschiera/HPC-Matrix/actions/workflows/ci.yml)

HPC-Matrix is a small C++20 project for exploring how memory access patterns,
cache locality, and CPU parallelism affect dense matrix multiplication. It
implements the same operation with progressively more efficient algorithms and
provides a reproducible benchmark that reports latency, throughput, and speedup.

The project is educational: it is intended to make performance trade-offs easy
to inspect, measure, and discuss. It is not a replacement for a production BLAS
implementation.

## Implemented algorithms

| Algorithm | Description |
| --- | --- |
| `naive` | Conventional `i-j-k` loop order used as the baseline. |
| `ikj` | Reordered loops that access rows more sequentially. |
| `blocked` | Cache-aware multiplication using configurable square tiles. |
| `threaded` | Row-partitioned `i-k-j` multiplication using `std::thread`. |

All implementations support rectangular matrices. Before a benchmark case is
timed, its output is checked against the naive implementation.

## Requirements

- A C++20 compiler (GCC 10+, Clang 12+, or a recent MSVC)
- CMake 3.16 or newer
- Python 3 with Matplotlib, only if you want to generate charts

## Build

For meaningful benchmark results, always use a Release build:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

## Run the tests

```bash
ctest --test-dir build --output-on-failure
```

To check memory safety and undefined behavior locally, create a separate build:

```bash
cmake -S . -B build-sanitize \
  -DCMAKE_BUILD_TYPE=Debug \
  -DHPC_MATRIX_ENABLE_SANITIZERS=ON
cmake --build build-sanitize --parallel
ctest --test-dir build-sanitize --output-on-failure
```

## Run the benchmark

The easiest way to get started on Linux or macOS is the helper script. It
configures an optimized build, recompiles only when necessary, and runs the
benchmark:

```bash
./benchmark.sh --quick
```

Other common commands are:

```bash
# Show all options and examples
./benchmark.sh --help

# Run the default benchmark
./benchmark.sh

# Run a single algorithm and matrix size
./benchmark.sh --size 512 --algorithm blocked

# Measure thread scaling
./benchmark.sh --size 512 --algorithm threaded --threads 1,2,4,8

# Run the extended preset
./benchmark.sh --full
```

The executable also accepts short options such as `-s`, `-a`, `-t`, `-r`, and
`-o`. Run `./benchmark.sh --help` for the complete reference. The default CSV is
created at `results/benchmark.csv`, including its parent directory when needed.

On Windows, use the CMake build commands above and run
`build\Release\hpc_benchmark.exe --help` (multi-configuration generator) or
`build\hpc_benchmark.exe --help` (single-configuration generator).

Each benchmark case includes one untimed warm-up run. The CSV output records
median and minimum execution time, standard deviation, GFLOP/s, speedup relative
to the naive case, and a checksum.

If `naive` is omitted, speedup is reported as zero because no baseline was
measured for that matrix size.

## Generate charts

Install the optional plotting dependency and generate charts from the CSV file:

```bash
python3 -m pip install -r scripts/requirements.txt
python3 scripts/plot_results.py results/benchmark.csv results/charts
```

The script creates latency, throughput, and threaded-scaling charts. Generated
CSV and PNG files are intentionally ignored by Git; publish selected, reviewed
results explicitly when documenting an experiment.

## Benchmark methodology

- Inputs are generated from deterministic seeds for reproducibility.
- Correctness checks and warm-up runs happen outside the timed region.
- `std::chrono::steady_clock` is used for monotonic timing.
- Multiple repetitions reduce the impact of transient system noise.
- GFLOP/s is calculated as `2N^3 / elapsed_seconds` for square matrices.
- A checksum keeps the computed result observable to the program.

For fair comparisons, close background applications, keep power and thermal
conditions consistent, record the compiler and flags, and run all algorithms on
the same machine. Results from different systems should not be compared without
including their hardware and software configuration.

## Project structure

```text
include/hpc_matrix/  Public matrix and algorithm interfaces
src/                 Library implementations
benchmarks/          Benchmark command-line application
tests/               Correctness and error-handling tests
scripts/             Result visualization tools
results/             Local benchmark data and charts
.github/workflows/   Continuous integration
```

## Roadmap

- Add transposed-right-hand-side multiplication.
- Combine cache blocking with multithreading.
- Compare against an optimized BLAS implementation.
- Record CPU/compiler metadata directly in benchmark output.
- Investigate explicit SIMD and OpenMP variants.
- Publish results and analysis for at least two CPU architectures.

## License

This project is available under the [MIT License](LICENSE).
