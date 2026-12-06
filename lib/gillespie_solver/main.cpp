#include <nlohmann/json.hpp>

// for convenience
using json = nlohmann::json;

# include "single_filament.h"
# include "multi_filament.h"
# include "equilibrium_filament.h"
# include "output_format.h"
# include "input_validation.h"

# include <string>
# include <memory>
# include <stdexcept>

std::unique_ptr<BasePrinter> printer_from_config(const json& config) {
    double print_interval = config.value("print_interval", 0.0);
    std::string print_mode = config.value("print_mode", std::string("standard"));
    printf("Print mode: %s, print interval: %f\n", print_mode.c_str(), print_interval);
    try {
        return make_printer(parse_print_mode(print_mode), print_interval);
    } catch (const std::invalid_argument& e) {
        printf("%s\n", e.what());
        return nullptr;
    }
}

int main(int argc, char* argv[]) {
    std::string json_path = "";

    // Parse command line arguments to determine run mode

    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "-in" && i + 1 < argc) {
            json_path = argv[i + 1];
            break;
        }
    }

    if (json_path.empty()) {
        printf("No input file specified, using 'cgc_input.json'\n");
        json_path = "cgc_input.json";
    }

    std::ifstream config_file(json_path);
    if (!config_file.is_open()) {
        printf("Failed to open JSON file: %s\n", json_path.c_str());
        return 1;
    }

    json config;
    try {
        config = json::parse(config_file);
    } catch (const json::parse_error& e) {
        printf("%s is not valid JSON: %s\n", json_path.c_str(), e.what());
        return 1;
    }

    // strict input: unknown keys, wrong types and missing required keys stop the run (src/capped_filaments/input_keys.json)
    InputCheck input_check = validate_input(config, input_spec());
    for (const auto& warning : input_check.warnings) {
        printf("Input warning: %s\n", warning.c_str());
    }
    if (!input_check.errors.empty()) {
        for (const auto& error : input_check.errors) {
            printf("Input error: %s\n", error.c_str());
        }
        printf("Refusing to run: %zu error(s) in %s. Valid keys: docs/interface.md\n", input_check.errors.size(), json_path.c_str());
        return 1;
    }

    if (!output_format::host_is_little_endian()) {
        printf("Big-endian machines are not supported: output files are little endian.\n");
        return 1;
    }

    std::string run_mode = config["run_mode"];
    if (run_mode == "single_filament") {
        double hydrolysis_rate = config["hydrolysis_rate"]; // rate of GTP hydrolysis
        double addition_rate = config["addition_rate"]; // rate of GTP monomer attachment
        double dissociation_rate = config["dissociation_rate"]; // rate of GDP monomer detachment
        
        double capping_rate = 0; // fraction of cappers
        if (config.find("capping_rate") == config.end()) {
            printf("No capping rate specified, set to 0.\n");
        } else {
            printf("Capping rate defined.\n");
            capping_rate = config["capping_rate"];
        }
        
        double sim_time = config["sim_time"]; // 5e5/k_h # as in SI
        int rng_seed = 123;
        if (config.find("rng_seed") != config.end()) {
            rng_seed = config["rng_seed"];
        } else {
            printf("No RNG seed specified, using 123\n");
        }

        bool monomer_lifetimes = false;
        if (config.find("monomer_lifetimes") != config.end()) {
            monomer_lifetimes = config["monomer_lifetimes"];
        }
        if (monomer_lifetimes) {
            printf("Tracking monomer lifetimes.\n");
        } else {
            printf("No tracking of monomer lifetimes.\n");
        }

        std::string lifetime_filename = "gillespie_monomer_lifetimes.bin";
        if (config.find("lifetime_filename") != config.end()) {
            printf("Lifetime filename specified.\n");
            lifetime_filename = config["lifetime_filename"];
        } else {
            printf("No lifetime filename specified, using default 'gillespie_monomer_lifetimes.bin'.\n");
        }

        SingleFilamentGillespie sv_solver(
            hydrolysis_rate, dissociation_rate,
            addition_rate, capping_rate,
            0.0, // reset rate: 0 means dissociation_rate (see SingleFilamentGillespie)
            monomer_lifetimes, lifetime_filename
        );
        sv_solver.initialize_rng(rng_seed);

        sv_solver.printer = printer_from_config(config);
        if (!sv_solver.printer) {
            return 1;
        }

        output_format::write_output_format(lifetime_filename, {});
        if (! sv_solver.run(sim_time)) {
            printf("Simulation failed on run.\n");
            return 1;
        };

        printf("Ran single filament simulation\n");
        printf("GTP: %d\n", sv_solver.gillespie_state->n_gtp);
        printf("GDP: %d\n", sv_solver.gillespie_state->n_gdp);

        return 0;
    } else if (run_mode == "multi_filament"){
        double hydrolysis_rate = config["hydrolysis_rate"]; // rate of GTP hydrolysis
        double addition_rate = config["addition_rate"]; // rate of GTP monomer attachment
        double dissociation_rate = config["dissociation_rate"]; // rate of GDP monomer detachment
        
        double capping_rate = 0; // fraction of cappers
        if (config.find("capping_rate") == config.end()) {
            printf("No capping rate specified, set to 0.\n");
        } else {
            printf("Capping rate defined.\n");
            capping_rate = config["capping_rate"];
        }

        double nucleation_rate = 0.0;
        if (config.find("nucleation_rate") == config.end()) {
            printf("No nucleation rate specified, set to addition rate.\n");
        } else {
            printf("Nucleation rate defined.\n");
            nucleation_rate = config["nucleation_rate"];
        }

        double denucleation_rate = 0.0;
        if (config.find("denucleation_rate") == config.end()) {
            printf("No denucleation rate specified, set dissociation rate.\n");
        } else {
            printf("Denucleation rate defined.\n");
            denucleation_rate = config["denucleation_rate"];
        }

        unsigned int monomer_reservoir = 0;
        if (config.find("monomer_reservoir") == config.end()) {
            printf("No monomer reservoir specified.\n");
        } else {
            printf("Monomer reservoir defined.\n");
            monomer_reservoir = config["monomer_reservoir"];
        }

        unsigned int gtp_reservoir = 0;
        if (config.find("gtp_reservoir") == config.end()) {
            printf("No GTP reservoir specified.\n");
        } else {
            printf("GTP reservoir defined.\n");
            gtp_reservoir = config["gtp_reservoir"];
        }

        double poly_mono_fraction = 0.0;
        if (config.find("poly_mono_fraction") == config.end()) {
            printf("No polymer to monomer fraction specified, using first order nucleation.\n");
        } else {
            poly_mono_fraction = config["poly_mono_fraction"];
            printf("Second order nucleation defined using polymer to monomer fraction %f\n", poly_mono_fraction);

            if (gtp_reservoir != 0) {
                printf("Second order nucleation with GTP reservoir is not implemented, please set either poly_mono_fraction or gtp_reservoir to 0.\n");
                return 1;
            }
        }

        bool second_order_start_growth = false;
        if (config.find("second_order_start_growth") == config.end()) {
            printf("No second order start growth specified.\n");
        } else {
            second_order_start_growth = config["second_order_start_growth"];
        }
        if (second_order_start_growth) {
            printf("Second order start growth defined.\n");

            if (poly_mono_fraction == 0.0) {
                printf("Second order start growth requires definition of poly_mono_fraction, which is currently not defined.\n");
                return 1;
            }
        } else {
            printf("No second order start growth specified.\n");
        }
        

        double splitting_rate = 0.0;
        if (config.find("splitting_rate") == config.end()) {
            printf("No splitting rate specified, no splitting reaction added.\n");
        } else {
            splitting_rate = config["splitting_rate"];
            printf("Splitting rate defined at %f\n", splitting_rate);
        }

        unsigned int capper_reservoir = 0;
        if (config.find("capper_reservoir") == config.end()) {
            printf("No capper reservoir specified.\n");
        } else {
            printf("Capper reservoir defined.\n");
            capper_reservoir = config["capper_reservoir"];
        }

        double sequestration_rate = 0.0;
        if (config.find("sequestration_rate") == config.end()) {
            printf("No sequestration rate specified, no sequestration reaction added.\n");
        } else {
            sequestration_rate = config["sequestration_rate"];
            printf("Sequestration rate defined at %f\n", sequestration_rate);

            if (!monomer_reservoir) {
                printf("Sequestration requires definition of a monomer reservoir, which is currently not defined.\n");
                return 1;
            }
            // the sequestration rate is divided by poly_mono_fraction (CapperMonomerReservoirSecondOrder)
            if (sequestration_rate != 0.0 && poly_mono_fraction == 0.0) {
                printf("Sequestration requires a non-zero poly_mono_fraction, which is currently not defined.\n");
                return 1;
            }
        }

        int rng_seed = 123;
        if (config.find("rng_seed") != config.end()) {
            rng_seed = config["rng_seed"];
        } else {
            printf("No RNG seed specified, using 123.\n");
        }

        double gtp_recovery_rate = 0.0;
        if (config.find("gtp_recovery_rate") == config.end()) {
            printf("No GTP recovery rate specified, set to hydrolysis rate.\n");
        } else {
            printf("GTP recovery rate defined.\n");
            gtp_recovery_rate = config["gtp_recovery_rate"];
        }

        // FRAP settings
        double frap_time = 0.0;
        if (config.find("frap_time") != config.end()) {
            frap_time = config["frap_time"];
            printf("FRAP time defined at %f\n", frap_time);
        }

        std::vector<unsigned int> fluorescence_limits;
        if (config.find("fluorescence_limits") != config.end()) {
            fluorescence_limits = config["fluorescence_limits"].get<std::vector<unsigned int>>();
            printf("Fluorescence limits defined at:");
            for (auto & limit : fluorescence_limits) {
                printf(" %d", limit);
            }
            printf("\n");
        }

        if (!frap_time && fluorescence_limits.size() > 0) {
            printf("Define a FRAP time to also use fluorescence limits.\n");
            return 1;
        }

        // lifetime settings
        bool monomer_lifetimes = false;
        if (config.find("monomer_lifetimes") != config.end()) {
            monomer_lifetimes = config["monomer_lifetimes"];
        }
        if (monomer_lifetimes) {
            printf("Tracking monomer lifetimes.\n");
        } else {
            printf("No tracking of monomer lifetimes.\n");
        }

        std::string lifetime_filename = "gillespie_monomer_lifetimes.bin";
        if (config.find("lifetime_filename") != config.end()) {
            printf("Lifetime filename specified.\n");
            lifetime_filename = config["lifetime_filename"];
        } else {
            printf("No lifetime filename specified, using default 'gillespie_monomer_lifetimes.bin'.\n");
        }

        double sim_time = config["sim_time"];

        std::unique_ptr<MultiFilament> sv_solver;
        if (frap_time > 0.0) {
            auto frap_solver = std::make_unique<FRAPSolver>(
                hydrolysis_rate, dissociation_rate,
                addition_rate, capping_rate, // capping rate 0
                nucleation_rate, denucleation_rate, // determine nucleation and denucleation automatically
                monomer_reservoir, capper_reservoir,
                poly_mono_fraction, sequestration_rate, splitting_rate,
                gtp_reservoir, gtp_recovery_rate, // gtp recovery rate = hydrolysis rate
                second_order_start_growth,
                monomer_lifetimes, lifetime_filename,
                frap_time
            );

            for (auto & limit : fluorescence_limits) {
                frap_solver->frap_state->add_fluorescence_limit(limit);
            }
            sv_solver = std::move(frap_solver);
        } else {
            sv_solver = std::make_unique<MultiFilament>(
                hydrolysis_rate, dissociation_rate,
                addition_rate, capping_rate, // capping rate 0
                nucleation_rate, denucleation_rate, // determine nucleation and denucleation automatically
                monomer_reservoir, capper_reservoir,
                poly_mono_fraction, sequestration_rate, splitting_rate,
                gtp_reservoir, gtp_recovery_rate, // gtp recovery rate = hydrolysis rate
                second_order_start_growth,
                monomer_lifetimes, lifetime_filename
            );
        }
        
        sv_solver->initialize_rng(rng_seed);

        sv_solver->printer = printer_from_config(config);
        if (!sv_solver->printer) {
            return 1;
        }

        output_format::write_output_format(lifetime_filename, fluorescence_limits);
        if (! sv_solver->run(sim_time)) {
            printf("Simulation failed on run.\n");
            return 1;
        };
        printf("Ran multi filament simulation\n");
        printf("Polymers: %d\n", (int)sv_solver->gillespie_state->polymers.size());
        printf("GTP: %d\n", sv_solver->gillespie_state->n_gtp);
        printf("GDP: %d\n", sv_solver->gillespie_state->n_gdp);
        printf("Cappers: %d\n", sv_solver->gillespie_state->n_cappers);
        return 0;
    } else if (run_mode == "equilibrium_filament") {
        double addition_rate = config["addition_rate"]; // rate of GTP monomer attachment
        double dissociation_rate = config["dissociation_rate"]; // rate of GDP monomer detachment
        
        double wegner_multiplier = 10.0;
        if (config.find("wegner_multiplier") != config.end()) {
            wegner_multiplier = config["wegner_multiplier"];
            printf("Wegner multiplier defined at %f\n", wegner_multiplier);
        } else {
            printf("No Wegner multiplier specified, using default 10.\n");
        }

        double capping_rate = 0; // fraction of cappers
        if (config.find("capping_rate") == config.end()) {
            printf("No capping rate specified, set to 0.\n");
        } else {
            printf("Capping rate defined.\n");
            capping_rate = config["capping_rate"];
        }

        unsigned int monomer_reservoir = 0;
        if (config.find("monomer_reservoir") == config.end()) {
            printf("Equilibrium filaments require a monomer to be set, but it is set to 0.\n");
            printf("Provide a value for 'monomer_reservoir' in input json.\n");
            return 1;
        } else {
            printf("Monomer reservoir defined.\n");
            monomer_reservoir = config["monomer_reservoir"];
        }

        double poly_mono_fraction = 0.0;
        if (config.find("poly_mono_fraction") == config.end()) {
            printf("No polymer to monomer fraction specified, using first order nucleation.\n");
        } else {
            poly_mono_fraction = config["poly_mono_fraction"];
            printf("Second order nucleation defined using polymer to monomer fraction %f\n", poly_mono_fraction);
        }

        unsigned int capper_reservoir = 0;
        if (config.find("capper_reservoir") == config.end()) {
            printf("No capper reservoir specified.\n");
        } else {
            printf("Capper reservoir defined.\n");
            capper_reservoir = config["capper_reservoir"];
        }

        int rng_seed = 123;
        if (config.find("rng_seed") != config.end()) {
            rng_seed = config["rng_seed"];
        } else {
            printf("No RNG seed specified, using 123.\n");
        }

        double frap_time = 0.0;
        if (config.find("frap_time") != config.end()) {
            frap_time = config["frap_time"];
            printf("FRAP time defined at %f\n", frap_time);
        }

        bool monomer_lifetimes = false;
        if (config.find("monomer_lifetimes") != config.end()) {
            monomer_lifetimes = config["monomer_lifetimes"];
        }
        if (monomer_lifetimes) {
            printf("Tracking monomer lifetimes.\n");
        } else {
            printf("No tracking of monomer lifetimes.\n");
        }

        std::string lifetime_filename = "gillespie_monomer_lifetimes.bin";
        if (config.find("lifetime_filename") != config.end()) {
            printf("Lifetime filename specified.\n");
            lifetime_filename = config["lifetime_filename"];
        } else {
            printf("No lifetime filename specified, using default 'gillespie_monomer_lifetimes.bin'.\n");
        }

        double sim_time = config["sim_time"];
        
        std::unique_ptr<EquilibriumFilament> sv_solver;
        if (frap_time > 0.0) {
            sv_solver = std::make_unique<EquilibriumFilamentFRAP>(
                addition_rate, dissociation_rate,
                wegner_multiplier,
                capping_rate,
                monomer_reservoir, capper_reservoir,
                poly_mono_fraction,
                monomer_lifetimes, lifetime_filename,
                frap_time
            );
        } else {
            sv_solver = std::make_unique<EquilibriumFilament>(
                addition_rate, dissociation_rate,
                wegner_multiplier,
                capping_rate,
                monomer_reservoir, capper_reservoir,
                poly_mono_fraction,
                monomer_lifetimes, lifetime_filename
            );
        }
        
        sv_solver->initialize_rng(rng_seed);

        // create printer class that prints only every once every print interval
        sv_solver->printer = printer_from_config(config);
        if (!sv_solver->printer) {
            return 1;
        } 

        output_format::write_output_format(lifetime_filename, {});
        if (! sv_solver->run(sim_time)) {
            printf("Simulation failed on run.\n");
            return 1;
        };
        printf("Ran equilibrium filament simulation\n");
        printf("Polymers: %d\n", (int)sv_solver->gillespie_state->polymers.size());
        printf("GTP: %d\n", sv_solver->gillespie_state->n_gtp);
        printf("GDP: %d\n", sv_solver->gillespie_state->n_gdp);
        printf("Cappers: %d\n", sv_solver->gillespie_state->n_cappers);
        return 0;
    } else {
        printf("Unknown run mode\n");
        return 1;
    }
    
}