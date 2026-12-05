add_library(
    Tests
    test_reactions.cpp
    test_input_validation.cpp
)

# needed to find header files
target_include_directories(Tests PUBLIC
    "${PROJECT_SOURCE_DIR}"
)
target_link_libraries(Tests GillespieSolver)