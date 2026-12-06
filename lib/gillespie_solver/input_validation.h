#pragma once
/// Strict checking of cgc_input.json against the key definition in src/capped_filaments/input_keys.json, which is
/// embedded at build time. Mirrors capped_filaments.input_keys.validate: unknown keys, wrong types, invalid choices
/// and missing required keys are errors; keys listed as 'ignored' for a run mode are warnings.

#include <nlohmann/json.hpp>

#include <string>
#include <vector>

/// Result of validate_input: the input is refused if `errors` is not empty.
struct InputCheck {
    std::vector<std::string> errors;
    std::vector<std::string> warnings;
};

/// The embedded key definition (parsed once).
const nlohmann::json& input_spec();

/// All keys of a run mode: common keys or those of the run mode it extends (minus 'exclude'), plus its own.
nlohmann::json mode_keys(const nlohmann::json& spec, const std::string& run_mode);

/// Check one input object against a key definition.
InputCheck validate_input(const nlohmann::json& config, const nlohmann::json& spec);
