#pragma once

#include "hpc_matrix/matrix.hpp"

#include <cstddef>

namespace hpc_matrix {

Matrix multiply_naive(const Matrix &left, const Matrix &right);
Matrix multiply_ikj(const Matrix &left, const Matrix &right);
Matrix multiply_blocked(const Matrix &left, const Matrix &right,
                        std::size_t block_size = 64);
Matrix multiply_threaded(const Matrix &left, const Matrix &right,
                         std::size_t thread_count = 0);

} // namespace hpc_matrix
