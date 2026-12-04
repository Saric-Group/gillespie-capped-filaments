#include "test_input_validation.h"
#include "input_validation.h"

#include <cstdio>

using json = nlohmann::json;

namespace {

bool expect(bool condition, const char* what) {
    if (!condition) {
        printf("input validation: %s\n", what);
    }
    return condition;
}

}  // namespace

int test_input_validation() {
    const json& spec = input_spec();
    bool ok = true;

    json good = {{"run_mode", "multi_filament"}, {"hydrolysis_rate", 0.4}, {"addition_rate", 100.0},
                 {"dissociation_rate", 6.5}, {"sim_time", 10.0}, {"monomer_reservoir", 1000},
                 {"capper_reservoir", 50.0}, {"fluorescence_limits", {3, 5}}, {"print_mode", "visualise"}};
    InputCheck check = validate_input(good, spec);
    ok &= expect(check.errors.empty() && check.warnings.empty(), "valid multi_filament input refused");

    json typo = good;
    typo["seed"] = 1;  // the key is rng_seed
    check = validate_input(typo, spec);
    ok &= expect(check.errors.size() == 1, "unknown key not reported");

    json wrong = good;
    wrong["monomer_reservoir"] = -5;
    wrong["capper_reservoir"] = 2.5;
    wrong["monomer_lifetimes"] = 1;
    wrong["print_mode"] = "fancy";
    wrong.erase("sim_time");
    check = validate_input(wrong, spec);
    ok &= expect(check.errors.size() == 5, "negative count, non-integral count, non-bool, bad choice, missing key");

    json equilibrium = {{"run_mode", "equilibrium_filament"}, {"addition_rate", 1.0}, {"dissociation_rate", 1.0},
                        {"monomer_reservoir", 100}, {"sim_time", 1.0}, {"nucleation_rate", 1.0}};
    check = validate_input(equilibrium, spec);
    ok &= expect(check.errors.empty() && check.warnings.size() == 1, "ignored key is not a warning");

    check = validate_input(json{{"run_mode", "no_such_mode"}}, spec);
    ok &= expect(check.errors.size() == 1, "unknown run_mode accepted");

    // every run mode resolves, and its required keys are reported when missing
    for (const auto& mode : spec.at("run_modes").items()) {
        check = validate_input(json{{"run_mode", mode.key()}}, spec);
        ok &= expect(!check.errors.empty(), "empty input of a run mode accepted");
    }
    return ok;
}
