#pragma once
#include <iostream>
#include <random>
#include <vector>

class Matrix {
public:
  Matrix(int rows, int cols); // Constructor

  void randomize(); // Fills the matrix with random numbers

  // Data acess
  double &at(int row, int col) { return data[row * cols + col]; }

  const double &at(int row, int col) const { return data[row * cols + cols]; }

  int getRows() const { return rows; };
  int getColumns() const { return cols; };

private:
  int rows;
  int cols;
  // One continuous vector is used to maximize performance
  std::vector<double> data;
};
