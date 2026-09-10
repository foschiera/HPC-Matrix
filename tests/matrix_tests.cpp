#include "hpc_matrix/algorithms.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

using hpc_matrix::Matrix;
int failures = 0;

void expect(const bool condition, const std::string &message) {
  if (!condition) {
    std::cerr << "FAILED: " << message << '\n';
    ++failures;
  }
}

bool equal(const Matrix &left, const Matrix &right, const double tolerance = 1.0e-10) {
  if (left.rows() != right.rows() || left.cols() != right.cols()) {
    return false;
  }
  for (std::size_t row = 0; row < left.rows(); ++row) {
    for (std::size_t col = 0; col < left.cols(); ++col) {
      if (std::abs(left(row, col) - right(row, col)) > tolerance) {
        return false;
      }
    }
  }
  return true;
}

Matrix sample_left() {
  Matrix matrix(2, 3);
  matrix(0, 0) = 1.0;
  matrix(0, 1) = 2.0;
  matrix(0, 2) = 3.0;
  matrix(1, 0) = 4.0;
  matrix(1, 1) = 5.0;
  matrix(1, 2) = 6.0;
  return matrix;
}

Matrix sample_right() {
  Matrix matrix(3, 2);
  matrix(0, 0) = 7.0;
  matrix(0, 1) = 8.0;
  matrix(1, 0) = 9.0;
  matrix(1, 1) = 10.0;
  matrix(2, 0) = 11.0;
  matrix(2, 1) = 12.0;
  return matrix;
}

void test_rectangular_multiplication() {
  const Matrix result = hpc_matrix::multiply_naive(sample_left(), sample_right());
  expect(result.rows() == 2 && result.cols() == 2,
         "multiplication returns the correct dimensions");
  expect(result(0, 0) == 58.0 && result(0, 1) == 64.0 && result(1, 0) == 139.0 &&
             result(1, 1) == 154.0,
         "naive multiplication returns the expected values");
}

void test_algorithms_agree() {
  Matrix left(7, 5);
  Matrix right(5, 9);
  left.fill_random(123);
  right.fill_random(456);
  const Matrix expected = hpc_matrix::multiply_naive(left, right);
  expect(equal(hpc_matrix::multiply_ikj(left, right), expected), "ikj matches naive");
  expect(equal(hpc_matrix::multiply_blocked(left, right, 3), expected),
         "blocked matches naive");
  expect(equal(hpc_matrix::multiply_threaded(left, right, 3), expected),
         "threaded matches naive");
}

void test_error_handling() {
  bool invalid_dimensions = false;
  try {
    const Matrix unused(0, 2);
  } catch (const std::invalid_argument &) {
    invalid_dimensions = true;
  }
  expect(invalid_dimensions, "zero-sized matrices are rejected");

  bool incompatible = false;
  try {
    const auto unused = hpc_matrix::multiply_naive(Matrix(2, 3), Matrix(2, 2));
  } catch (const std::invalid_argument &) {
    incompatible = true;
  }
  expect(incompatible, "incompatible multiplication is rejected");

  bool out_of_range = false;
  try {
    Matrix matrix(2, 2);
    static_cast<void>(matrix.at(2, 0));
  } catch (const std::out_of_range &) {
    out_of_range = true;
  }
  expect(out_of_range, "checked access rejects invalid indices");
}

} // namespace

int main() {
  test_rectangular_multiplication();
  test_algorithms_agree();
  test_error_handling();
  if (failures != 0) {
    std::cerr << failures << " test(s) failed\n";
    return 1;
  }
  std::cout << "All tests passed\n";
  return 0;
}
