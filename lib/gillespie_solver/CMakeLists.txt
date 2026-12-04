add_library(
    GillespieSolver
    equilibrium_filament.cpp
    gillespie_solver.cpp
    gillespie_states.cpp
    input_validation.cpp
    multi_filament.cpp
    output_format.cpp
    printers.cpp
    rate_calculators.cpp
    reactions.cpp
    single_filament.cpp
)

# output_format.cpp writes output_format.json
target_link_libraries(GillespieSolver nlohmann_json::nlohmann_json)

# input_keys_spec.h is generated from src/capped_filaments/input_keys.json (lib/cmake/CMakeLists.txt)
target_include_directories(GillespieSolver PUBLIC ${CGC_GENERATED_DIR})
