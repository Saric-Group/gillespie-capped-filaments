# include "printers.h"

PrintMode parse_print_mode(const std::string& name) {
    if (name == "standard") return PrintMode::Standard;
    if (name == "visualise") return PrintMode::Visualise;
    throw std::invalid_argument("Unknown print_mode '" + name + "', use 'standard' or 'visualise'.");
}

std::unique_ptr<BasePrinter> make_printer(PrintMode mode, float print_interval) {
    switch (mode) {
        case PrintMode::Visualise:
            return std::make_unique<VisualisationPrinter>(print_interval);
        case PrintMode::Standard:
        default:
            return std::make_unique<PrintGillespieState>(print_interval);
    }
}

PrintGillespieState::PrintGillespieState(float print_interval) {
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
            "Time: %Lf, dt: %f\n", 
            gillespie_solver->gillespie_state->time, 
            gillespie_solver->get_dt()
        );
    
        this->interval_times_file.write(
            reinterpret_cast<char*>(&gillespie_solver->gillespie_state->time), 
            sizeof gillespie_solver->gillespie_state->time
        );
        
        // write number of polymers to file
        this->length_buffer = gillespie_solver->gillespie_state->polymers.size();
        this->lengths_file.write(reinterpret_cast<char*>(&this->length_buffer), sizeof length_buffer);
        
        // write number of cappers to file
        this->length_buffer = gillespie_solver->gillespie_state->n_cappers;
        this->cappers_file.write(
            reinterpret_cast<char *>(&this->length_buffer), 
            sizeof this->length_buffer
        );
        
        this->length_buffer = gillespie_solver->gillespie_state->n_sequestrated;
        this->sequestrated_file.write(
            reinterpret_cast<char *>(&this->length_buffer), 
            sizeof this->length_buffer
        );

        // for each polymer write length to length file and index to cappers file if capped
        this->p_index_buffer = 0;
        unsigned int n_cappers_found = 0;
        unsigned int n_sequestrated_found = 0;
        for(auto & polymer: gillespie_solver->gillespie_state->polymers) {
            this->length_buffer = polymer.monomers.size();
            this->lengths_file.write(reinterpret_cast<char*>(&length_buffer), sizeof length_buffer);
            if (polymer.monomers.back() == 2) {
                this->cappers_file.write(reinterpret_cast<char*>(&this->p_index_buffer), sizeof this->p_index_buffer);
                n_cappers_found++;
            }
            if (polymer.is_sequestrated) {
                n_sequestrated_found++;
                this->sequestrated_file.write(reinterpret_cast<char*>(&this->p_index_buffer), sizeof this->p_index_buffer);
            }
            this->p_index_buffer++;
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
    this->dt_buffer = gillespie_solver->get_dt();
    // write time to file
    this->times_file.write(reinterpret_cast<char*>(&this->dt_buffer), sizeof this->dt_buffer);

    // write reaction index to file
    this->process_file.write(
        reinterpret_cast<char *>(&gillespie_solver->reaction_index), 
        sizeof gillespie_solver->reaction_index
    );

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