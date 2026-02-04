cmake_minimum_required(VERSION 3.10);

project(HTP-Matrix VERSION 1.0);

set(CMAKE_CXX_STANDARD 20);
set(CMAKE_CXX_STANDARD_REQUIRED True);

# Avisos de compilacao
add_compile_options(-Wall -Wextra -Wpedantic);

add_executable(
  main.cpp
)
