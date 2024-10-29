cmake_minimum_required(VERSION 3.10)
project(CappedFilaments)

# Collect all source files in lib/gillespie_solver
# file(GLOB GILLESPIE_SOLVER_SOURCES ${CMAKE_SOURCE_DIR}/../gillespie_solver/*.cpp)

# make a library from source files
add_subdirectory(${CMAKE_SOURCE_DIR}/../gillespie_solver GillespieSolver)

# Add the executable with the collected source files
add_executable(cgcfilaments ${CMAKE_SOURCE_DIR}/../gillespie_solver/main.cpp)

# link the executable with the library 
# done as in here (https://cmake.org/cmake/help/latest/guide/tutorial/Adding%20a%20Library.html#exercise-1-creating-a-library)
target_link_libraries(cgcfilaments GillespieSolver)
# there's also this in the tutorial but seems to not do anything
# target_include_directories(cgcfilaments PUBLIC "${PROJECT_BINARY_DIR}" "${PROJECT_SOURCE_DIR}")

set(CMAKE_CXX_COMPILER "/usr/bin/g++")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# Specify additional compiler flags
if (APPLE)
    target_compile_options(GillespieSolver PRIVATE -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++)
elseif (UNIX)
    target_compile_options(GillespieSolver PRIVATE -Wall -Wextra -Wpedantic -std=c++14)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14)
else ()
    message("Unsupported platform, compilation might fail.")
    target_compile_options(GillespieSolver PRIVATE -Wall -Wextra -Wpedantic -std=c++14) # -stdlib=libc++)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14) # -stdlib=libc++)
endif ()

# this was added at some point but seems unnecessary
# target_include_directories(cgcfilaments PUBLIC "${PROJECT_BINARY_DIR}")