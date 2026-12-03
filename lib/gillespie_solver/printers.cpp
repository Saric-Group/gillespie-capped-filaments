# include "printers.h"

PrintMode parse_print_mode(const std::string& name) {
    if (name == "standard") return PrintMode::Standard;
    if (name == "visualise") return PrintMode::Visualise;
    throw std::invalid_argument("Unknown print_mode '" + name + "', use 'standard' or 'visualise'.");
}

std::unique_ptr<BasePrinter> make_printer(PrintMode mode, double print_interval) {
    switch (mode) {
        case PrintMode::Visualise:
            return std::make_unique<VisualisationPrinter>(print_interval);
        case PrintMode::Standard:
        default:
            return std::make_unique<PrintGillespieState>(print_interval);
    }
}

PrintGillespieState::PrintGillespieState(double print_interval) {
    this->print_interval = print_interval;
    this->times_file = std::ofstream("gillespie_timesteps.bin", std::ios::binary);
    this->interval_times_file = std::ofstream("gillespie_interval_times.bin", std::ios::binary);
    this->lengths_file = std::ofstream("gillespie_lengths.bin", std::ios::binary);
    this->process_file = std::ofstream("gillespie_process.bin", std::ios::binary);
    this->cappers_file = std::ofstream("gillespie_cappers.bin", std::ios::binary);
    this->sequestrated_file = std::ofstream("gillespie_sequestrated.bin", std::ios::binary);
    printf("Print interval: %f\n", this->print_interval);
}

void PrintGillespieState::finish() {
    // TODO: why does this not work in the destructor
    // first write all leftover buffers
    this->times_file.flush();
    this->lengths_file.flush();
    this->process_file.flush();
    this->interval_times_file.flush();
    this->cappers_file.flush();
    this->sequestrated_file.flush();
    // then close files
    this->times_file.close();
    this->lengths_file.close();
    this->process_file.close();
    this->interval_times_file.close();
    this->cappers_file.close();
    this->sequestrated_file.close();
}

void PrintGillespieState::print(GillespieSolver* gillespie_solver) {
    if ((gillespie_solver->gillespie_state->time - this->last_print) >= this->print_interval) {
        // as a little help, print the current time, percentage of simulation time and size of timestep to console
        std::printf(
            "Time: %f, dt: %f\n", 
            gillespie_solver->gillespie_state->time, 
            gillespie_solver->get_dt()
        );
    
        using namespace output_format;
        write_binary<real_t>(this->interval_times_file, gillespie_solver->gillespie_state->time);

        // frame headers: number of polymers, cappers and sequestered complexes
        write_binary<count_t>(this->lengths_file, gillespie_solver->gillespie_state->polymers.size());
        write_binary<count_t>(this->cappers_file, gillespie_solver->gillespie_state->n_cappers);
        write_binary<count_t>(this->sequestrated_file, gillespie_solver->gillespie_state->n_sequestrated);

        // for each polymer write length to length file and index to cappers file if capped
        count_t p_index = 0;
        unsigned int n_cappers_found = 0;
        unsigned int n_sequestrated_found = 0;
        for(auto & polymer: gillespie_solver->gillespie_state->polymers) {
            write_binary<count_t>(this->lengths_file, polymer.monomers.size());
            if (polymer.monomers.back() == 2) {
                write_binary<count_t>(this->cappers_file, p_index);
                n_cappers_found++;
            }
            if (polymer.is_sequestrated) {
                n_sequestrated_found++;
                write_binary<count_t>(this->sequestrated_file, p_index);
            }
            p_index++;
        }

        // check if all cappers where found
        if (gillespie_solver->gillespie_state->n_cappers != n_cappers_found) {
            std::printf(
                "Warning: number of cappers %u does not match number of capped polymers %u\n", 
                gillespie_solver->gillespie_state->n_cappers, 
                n_cappers_found
            );
        }

        if (gillespie_solver->gillespie_state->n_sequestrated != n_sequestrated_found) {
            std::printf(
                "Warning: number of sequestrated polymers %u does not match number of sequestrated polymers found %u\n", 
                gillespie_solver->gillespie_state->n_sequestrated, 
                n_sequestrated_found
            );
        }

        // set last print time
        this->last_print = gillespie_solver->gillespie_state->time;
    }
    // every step: time step and id of the reaction that fired
    output_format::write_binary<output_format::real_t>(this->times_file, gillespie_solver->get_dt());
    output_format::write_binary<output_format::reaction_t>(this->process_file, gillespie_solver->reaction_index);

    // printf("n filaments: %d, reaction index: %d\n", (int)gillespie_solver->gillespie_state->polymers.size(), gillespie_solver->reaction_index);
    // printf("Last print time: %f, Current time: %f\n", this->last_print, gillespie_solver->time);
}

void VisualisationPrinter::finish() {
    // first write all leftover buffers
    this->visualisation_file.flush();
    // then close files
    this->visualisation_file.close();

    PrintGillespieState::finish();
}

void VisualisationPrinter::print(GillespieSolver* gillespie_solver) {
    if ((gillespie_solver->gillespie_state->time - this->last_print) >= this->print_interval) {
        // Write step
        this->visualisation_file << "TIME: " << gillespie_solver->gillespie_state->time << "\n";

        // for each polymer write monomer types to file
        for (auto &polymer: gillespie_solver->gillespie_state->polymers) {
            for (int monomer: polymer.monomers) {
                this->visualisation_file << monomer << " ";
            }
            this->visualisation_file << "\n";
        }
    }
    
    // base class writes its own files and updates last_print
    PrintGillespieState::print(gillespie_solver);
}