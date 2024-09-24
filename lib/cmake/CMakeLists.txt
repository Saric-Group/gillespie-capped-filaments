cmake_minimum_required(VERSION 3.10)
project(CappedFilaments)

# Collect all source files in lib/gillespie_solver
file(GLOB GILLESPIE_SOLVER_SOURCES ${CMAKE_SOURCE_DIR}/../gillespie_solver/*.cpp)

# Add the executable with the collected source files
add_executable(cgcfilaments ${GILLESPIE_SOLVER_SOURCES})

set(CMAKE_CXX_COMPILER "/usr/bin/g++")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# Specify additional compiler flags
if (APPLE)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++)
elseif (UNIX)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14)
else ()
    message("Unsupported platform, compilation might fail.")
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14) # -stdlib=libc++)
endif ()

target_include_directories(cgcfilaments PUBLIC "${PROJECT_BINARY_DIR}")