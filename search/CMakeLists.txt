cmake_minimum_required(VERSION 3.12)
project(tau_bded_search LANGUAGES CXX)

find_package(Threads REQUIRED)

add_executable(exact_search
  exact_search.cpp
  Graph.cpp)

target_compile_features(exact_search PRIVATE cxx_std_17)
target_compile_options(exact_search PRIVATE -O3)
target_link_libraries(exact_search PRIVATE Threads::Threads)
