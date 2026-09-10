#include "hpc_matrix/matrix.hpp"

#include <limits>
#include <random>
#include <stdexcept>

namespace hpc_matrix {

Matrix::Matrix(const std::size_t rows, const std::size_t cols)
    : rows_(rows), cols_(cols) {
  if (rows == 0 || cols == 0) {
    throw std::invalid_argument("matrix dimensions must be greater than zero");
  }
  if (cols > std::numeric_limits<std::size_t>::max() / rows) {
    throw std::length_error("matrix dimensions are too large");
  }
  data_.resize(rows * cols, 0.0);
}

double &Matrix::at(const std::size_t row, const std::size_t col) {
  if (row >= rows_ || col >= cols_) {
    throw std::out_of_range("matrix index is out of range");
  }
  return (*this)(row, col);
}

const double &Matrix::at(const std::size_t row, const std::size_t col) const {
  if (row >= rows_ || col >= cols_) {
    throw std::out_of_range("matrix index is out of range");
  }
  return (*this)(row, col);
}

void Matrix::fill_random(const std::uint32_t seed, const double minimum,
                         const double maximum) {
  if (minimum > maximum) {
    throw std::invalid_argument("minimum must not be greater than maximum");
  }

  std::mt19937 generator(seed);
  std::uniform_real_distribution<double> distribution(minimum, maximum);
  for (double &value : data_) {
    value = distribution(generator);
  }
}

double Matrix::checksum() const noexcept {
  double result = 0.0;
  for (const double value : data_) {
    result += value;
  }
  return result;
}

} // namespace hpc_matrix
