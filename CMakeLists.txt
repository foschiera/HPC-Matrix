cmake_minimum_required(VERSION 3.16)

project(HPCMatrix VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(HPC_MATRIX_BUILD_TESTS "Build the test suite" ON)
option(HPC_MATRIX_ENABLE_SANITIZERS "Enable AddressSanitizer and UBSan" OFF)

find_package(Threads REQUIRED)

function(hpc_matrix_set_warnings target)
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4)
  else()
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
endfunction()

add_library(hpc_matrix
  src/matrix.cpp
  src/algorithms.cpp
)
target_include_directories(hpc_matrix PUBLIC include)
target_link_libraries(hpc_matrix PUBLIC Threads::Threads)
hpc_matrix_set_warnings(hpc_matrix)

if(HPC_MATRIX_ENABLE_SANITIZERS AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(hpc_matrix PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(hpc_matrix PUBLIC -fsanitize=address,undefined)
endif()

add_executable(hpc_benchmark benchmarks/benchmark.cpp)
target_link_libraries(hpc_benchmark PRIVATE hpc_matrix)
hpc_matrix_set_warnings(hpc_benchmark)

if(HPC_MATRIX_BUILD_TESTS)
  include(CTest)
  add_executable(hpc_matrix_tests tests/matrix_tests.cpp)
  target_link_libraries(hpc_matrix_tests PRIVATE hpc_matrix)
  hpc_matrix_set_warnings(hpc_matrix_tests)
  add_test(NAME matrix_tests COMMAND hpc_matrix_tests)
  add_test(NAME benchmark_help COMMAND hpc_benchmark --help)
endif()
