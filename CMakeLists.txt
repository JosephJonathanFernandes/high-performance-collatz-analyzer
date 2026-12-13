cmake_minimum_required(VERSION 3.10)
project(CollatzAnalyzer)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED True)

find_package(Threads REQUIRED)

# Enable maximum optimizations for the compiler
if(MSVC)
    # /DNOMINMAX prevents windows.h from defining min/max macros that clash with std::min/std::max
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /O2 /W3 /DNOMINMAX")
else()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -march=native -Wall -Wextra -Wpedantic")
endif()

# Main Application Binary
add_executable(collatz src/main.cpp)
target_include_directories(collatz PRIVATE src)
target_link_libraries(collatz PRIVATE Threads::Threads)

# Test Binary
add_executable(collatz_test tests/test_collatz.cpp)
target_include_directories(collatz_test PRIVATE src)
target_link_libraries(collatz_test PRIVATE Threads::Threads)
