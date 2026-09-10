#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace hpc_matrix {

class Matrix {
public:
  Matrix(std::size_t rows, std::size_t cols);

  [[nodiscard]] std::size_t rows() const noexcept { return rows_; }
  [[nodiscard]] std::size_t cols() const noexcept { return cols_; }

  double &operator()(std::size_t row, std::size_t col) noexcept {
    return data_[row * cols_ + col];
  }

  const double &operator()(std::size_t row, std::size_t col) const noexcept {
    return data_[row * cols_ + col];
  }

  double &at(std::size_t row, std::size_t col);
  const double &at(std::size_t row, std::size_t col) const;

  void fill_random(std::uint32_t seed, double minimum = -1.0, double maximum = 1.0);
  [[nodiscard]] double checksum() const noexcept;

private:
  std::size_t rows_;
  std::size_t cols_;
  std::vector<double> data_;
};

} // namespace hpc_matrix
