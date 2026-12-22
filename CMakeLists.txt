cmake_minimum_required(VERSION 3.20)
project(mc_pricer CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# Warnings. No fast-math on any compiler: it breaks reproducibility.
if(MSVC)
  add_compile_options(/W4 /permissive- /fp:precise /utf-8)
else()
  add_compile_options(-Wall -Wextra -Wpedantic -Wconversion -Wshadow)
endif()

# GoogleTest
include(FetchContent)
FetchContent_Declare(googletest
  URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.zip
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)   # needed with MSVC
FetchContent_MakeAvailable(googletest)

# Core library
add_library(mcp
  src/black_scholes.cpp
  src/rng.cpp
  src/path_generator.cpp
  src/payoff.cpp
  src/stats.cpp
  src/pricer.cpp)
target_include_directories(mcp PUBLIC include)

# Apps
foreach(app price convergence variance_reduction bench_threads)
  add_executable(${app} apps/${app}.cpp)
  target_link_libraries(${app} PRIVATE mcp)
endforeach()

# Tests
enable_testing()
add_executable(tests
  tests/test_sanity.cpp
  tests/test_black_scholes.cpp
  tests/test_stats.cpp
  tests/test_rng.cpp
  tests/test_paths.cpp
  tests/test_payoff.cpp
  tests/test_pricer.cpp)
target_link_libraries(tests PRIVATE mcp GTest::gtest_main)
include(GoogleTest)
gtest_discover_tests(tests)
