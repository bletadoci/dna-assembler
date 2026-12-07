cmake_minimum_required(VERSION 3.10)
project(dna_assembler CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O2")

add_library(dnacore STATIC
  src/agreement.cpp src/assembler.cpp src/graph.cpp src/kmer_indeks.cpp
  src/mutations.cpp src/overlap.cpp src/simulator.cpp src/stats.cpp)
target_include_directories(dnacore PUBLIC include)
if(MSVC)
  target_compile_options(dnacore PRIVATE /W3)
else()
  target_compile_options(dnacore PRIVATE -Wall -Wextra)
endif()
find_package(Threads REQUIRED)
target_link_libraries(dnacore PUBLIC Threads::Threads)
if(WIN32)
  target_link_libraries(dnacore PUBLIC psapi)
endif()

add_executable(dnaasm src/main.cpp)
target_link_libraries(dnaasm dnacore)

add_executable(dnatests tests/test_main.cpp)
target_link_libraries(dnatests dnacore)

enable_testing()
add_test(NAME unit COMMAND dnatests)
