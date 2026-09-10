#!/usr/bin/env bash

set -euo pipefail

project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
build_dir=${HPC_MATRIX_BUILD_DIR:-"${project_dir}/build"}

cmake -S "${project_dir}" -B "${build_dir}" -DCMAKE_BUILD_TYPE=Release
cmake --build "${build_dir}" --target hpc_benchmark --parallel

cd "${project_dir}"
exec "${build_dir}/hpc_benchmark" "$@"
