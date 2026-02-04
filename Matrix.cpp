#include "Matrix.hpp"
#include <random>

Matrix::Matrix(int r, int c) : rows(r), cols(c) {
  // Allocates space for the matrix
  // Initializes all values as zero
  data.resize(rows * cols, 0.0);
}

void Matrix::randomize() {
  std::random_device rd;
  std::mt19937 gen(rd());
  std::uniform_real_distribution<> dis(-10.0, 10); // Range

  for (auto &val : data) {
    val = dis(gen);
  }
}
