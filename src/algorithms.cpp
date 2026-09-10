#include "hpc_matrix/algorithms.hpp"

#include <algorithm>
#include <functional>
#include <stdexcept>
#include <thread>
#include <vector>

namespace hpc_matrix {
namespace {

void validate_dimensions(const Matrix &left, const Matrix &right) {
  if (left.cols() != right.rows()) {
    throw std::invalid_argument("incompatible matrix dimensions");
  }
}

void multiply_rows(const Matrix &left, const Matrix &right, Matrix &result,
                   const std::size_t first_row, const std::size_t last_row) {
  for (std::size_t row = first_row; row < last_row; ++row) {
    for (std::size_t inner = 0; inner < left.cols(); ++inner) {
      const double left_value = left(row, inner);
      for (std::size_t col = 0; col < right.cols(); ++col) {
        result(row, col) += left_value * right(inner, col);
      }
    }
  }
}

} // namespace

Matrix multiply_naive(const Matrix &left, const Matrix &right) {
  validate_dimensions(left, right);
  Matrix result(left.rows(), right.cols());

  for (std::size_t row = 0; row < left.rows(); ++row) {
    for (std::size_t col = 0; col < right.cols(); ++col) {
      double sum = 0.0;
      for (std::size_t inner = 0; inner < left.cols(); ++inner) {
        sum += left(row, inner) * right(inner, col);
      }
      result(row, col) = sum;
    }
  }
  return result;
}

Matrix multiply_ikj(const Matrix &left, const Matrix &right) {
  validate_dimensions(left, right);
  Matrix result(left.rows(), right.cols());
  multiply_rows(left, right, result, 0, left.rows());
  return result;
}

Matrix multiply_blocked(const Matrix &left, const Matrix &right,
                        const std::size_t block_size) {
  validate_dimensions(left, right);
  if (block_size == 0) {
    throw std::invalid_argument("block size must be greater than zero");
  }

  Matrix result(left.rows(), right.cols());
  for (std::size_t ii = 0; ii < left.rows(); ii += block_size) {
    for (std::size_t kk = 0; kk < left.cols(); kk += block_size) {
      for (std::size_t jj = 0; jj < right.cols(); jj += block_size) {
        const std::size_t row_end = std::min(ii + block_size, left.rows());
        const std::size_t inner_end = std::min(kk + block_size, left.cols());
        const std::size_t col_end = std::min(jj + block_size, right.cols());
        for (std::size_t row = ii; row < row_end; ++row) {
          for (std::size_t inner = kk; inner < inner_end; ++inner) {
            const double left_value = left(row, inner);
            for (std::size_t col = jj; col < col_end; ++col) {
              result(row, col) += left_value * right(inner, col);
            }
          }
        }
      }
    }
  }
  return result;
}

Matrix multiply_threaded(const Matrix &left, const Matrix &right,
                         std::size_t thread_count) {
  validate_dimensions(left, right);
  Matrix result(left.rows(), right.cols());

  if (thread_count == 0) {
    thread_count = std::thread::hardware_concurrency();
  }
  thread_count = std::max<std::size_t>(1, thread_count);
  thread_count = std::min(thread_count, left.rows());

  std::vector<std::thread> workers;
  workers.reserve(thread_count);
  const std::size_t rows_per_thread = left.rows() / thread_count;
  const std::size_t remainder = left.rows() % thread_count;

  std::size_t first_row = 0;
  for (std::size_t index = 0; index < thread_count; ++index) {
    const std::size_t row_count = rows_per_thread + (index < remainder ? 1 : 0);
    const std::size_t last_row = first_row + row_count;
    workers.emplace_back(multiply_rows, std::cref(left), std::cref(right),
                         std::ref(result), first_row, last_row);
    first_row = last_row;
  }
  for (std::thread &worker : workers) {
    worker.join();
  }
  return result;
}

} // namespace hpc_matrix
