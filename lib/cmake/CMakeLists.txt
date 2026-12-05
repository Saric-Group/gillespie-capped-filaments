cmake_minimum_required(VERSION 3.10)
project(CappedFilaments)

# get external libraries
# Include conda environment paths
find_package(nlohmann_json 3.2.0 REQUIRED)

# embed the input key definition (single source: src/capped_filaments/input_keys.json) into the solver;
# CMake reconfigures when the JSON changes
set(INPUT_KEYS_FILE ${CMAKE_SOURCE_DIR}/../../src/capped_filaments/input_keys.json)
set(CGC_GENERATED_DIR ${CMAKE_BINARY_DIR}/generated)
file(READ ${INPUT_KEYS_FILE} INPUT_KEYS_JSON)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${INPUT_KEYS_FILE})
configure_file(${CMAKE_SOURCE_DIR}/../gillespie_solver/input_keys_spec.h.in ${CGC_GENERATED_DIR}/input_keys_spec.h @ONLY)

# make a library from source files
add_subdirectory(${CMAKE_SOURCE_DIR}/../gillespie_solver GillespieSolver)

# Add the executable with the collected source files
add_executable(cgcfilaments ${CMAKE_SOURCE_DIR}/../gillespie_solver/main.cpp)

# link the executable with the library 
# done as in here https://cmake.org/cmake/help/latest/guide/tutorial/Adding%20a%20Library.html#exercise-1-creating-a-library
target_link_libraries(cgcfilaments GillespieSolver nlohmann_json::nlohmann_json)
# there's also this in the tutorial but seems to not do anything
set(PROJECT_SOURCE_DIR ${CMAKE_SOURCE_DIR}/../gillespie_solver)
include_directories("${PROJECT_SOURCE_DIR}")
# taken from https://cmake.org/cmake/help/book/mastering-cmake/chapter/Testing%20With%20CMake%20and%20CTest.html

enable_testing()
add_subdirectory(${CMAKE_SOURCE_DIR}/../test Tests)
add_executable(TestInstantiator ${CMAKE_SOURCE_DIR}/../test/test_instantiator.cpp)
target_link_libraries(TestInstantiator GillespieSolver Tests)

add_test(NAME TestInstantiator COMMAND TestInstantiator)

set(CMAKE_CXX_COMPILER "/usr/bin/g++")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# Specify additional compiler flags
if (APPLE)
    target_compile_options(GillespieSolver PRIVATE -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++)
    target_compile_options(Tests PRIVATE -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++)
    target_compile_options(TestInstantiator PRIVATE -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++)
elseif (UNIX)
    target_compile_options(GillespieSolver PRIVATE -Wall -Wextra -Wpedantic -std=c++14)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14)
    target_compile_options(Tests PRIVATE -Wall -Wextra -Wpedantic -std=c++14)
    target_compile_options(TestInstantiator PRIVATE -Wall -Wextra -Wpedantic -std=c++14)
else ()
    message("Unsupported platform, compilation might fail.")
    target_compile_options(GillespieSolver PRIVATE -Wall -Wextra -Wpedantic -std=c++14) # -stdlib=libc++)
    target_compile_options(cgcfilaments PRIVATE -Wall -Wextra -Wpedantic -std=c++14) # -stdlib=libc++)
    target_compile_options(Tests PRIVATE -Wall -Wextra -Wpedantic -std=c++14) # -stdlib=libc++)
    target_compile_options(TestInstantiator PRIVATE -Wall -Wextra -Wpedantic -std=c++14) # -stdlib=libc++)
endif ()

# this was added at some point but seems unnecessary
# target_include_directories(cgcfilaments PUBLIC "${PROJECT_BINARY_DIR}")