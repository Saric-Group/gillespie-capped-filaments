# include <vector>
# include <random>
# include <iostream>
# include <fstream>

# include "gillespie_solver.h"
# include "reactions.h"
# include "gillespie_states.h"
template <class STATE>
GillespieSolver<STATE>::~GillespieSolver(){
    if (this->generator != nullptr) {
        delete this->generator;
    }
    if (this->uniform_dist != nullptr) {
        delete this->uniform_dist;
    }
};
template <class STATE>
void GillespieSolver<STATE>::add_reaction(std::unique_ptr<BaseReaction> reaction) {
    this->reactions.emplace_back(std::move(reaction));
    this->rates.push_back(0);
}
template <class STATE>
int GillespieSolver<STATE>::step() {
    // Calculate total reaction rate
    this->step_rate = 0;
    for (unsigned int i = 0; i < this->reactions.size(); i++) {
        // auto state = dynamic_cast<STATE*>(&this->gillespie_state); maybe one day this will differentiate between types of states
        if (! this->reactions[i]->rate_calculator->calculate_rate(this->gillespie_state, &(this->rates[i]))) {
            printf("Rate calculation failed at index %d\n", i);
            return 0;
        }
        this->step_rate += rates[i];
    }
    if (this->step_rate == 0.F) {
        std::printf("No reactions possible\n");
        return 0;
    }
    // Generate time step
    this->dt = -std::log(this->uniform_dist->operator()(*this->generator)) / this->step_rate;
    
    // Determine which reaction will occur
    this->reaction_index = 0;
    this->rate_sum = 0;
    this->r2 = this->uniform_dist->operator()(*this->generator)*this->step_rate;
    for (unsigned int i = 0; i < this->reactions.size(); i++) {
        rate_sum += this->rates[i];
        if (r2<rate_sum) {
            reaction_index = i;
            break;
        }
    }

    // Perform reaction
    this->react_random_number = this->uniform_dist->operator()(*this->generator);
    if (this->react_random_number == 1.F) {
        // set to 0.F if random number is accidentally endpoint
        // Apparently in most compilers there is a rare chance that the random number is 1
        // https://en.cppreference.com/w/cpp/numeric/random/uniform_real_distribution
        this->react_random_number = 0.F;
    }
    if (! this->reactions[reaction_index]->react(this->gillespie_state, &this->react_random_number)) {
        std::printf("Reaction failed\nReaction rates\n");
        for (unsigned int i = 0; i < this->reactions.size(); i++) {
            std::printf("%f\n", this->rates[i]);
        }
        std::printf("Rate sum: %f\n", rate_sum);
        std::printf("Reaction index: %d\n", reaction_index);
        return 0;
    }
    this->time += dt;
    return 1;
}
template <class STATE>
int GillespieSolver<STATE>::run(float t_max) {
    std::ofstream times_file("gillespie_times.bin", std::ios::binary);
    std::ofstream lengths_file("gillespie_lengths.bin", std::ios::binary);
    std::ofstream process_file("gillespie_process.bin", std::ios::binary);
    long unsigned int length_buffer{0};

    while (this->time < t_max) {
        if (! this->step()) {
            std::printf("Step failed for time %f\n", this->time);
            return 0;
        }

        times_file.write(reinterpret_cast<char*>(&this->time), sizeof this->time);
        length_buffer = this->gillespie_state.polymers.size();
        lengths_file.write(reinterpret_cast<char*>(&length_buffer), sizeof length_buffer);
        for(auto & polymer: this->gillespie_state.polymers) {
            length_buffer = polymer.monomers.size();
            lengths_file.write(reinterpret_cast<char*>(&length_buffer), sizeof length_buffer);
            // std::cout << length_buffer << " ";
        }
        // std::cout << std::endl;
        process_file.write(reinterpret_cast<char *>(&this->reaction_index), sizeof this->reaction_index);
        // std::cout << this->time << " " << this->reaction_index << " " << this->gillespie_state.polymers[0].monomers.size() << "\n";
    }
    return 1;
}

template class GillespieSolver<GillespieState>; // now this is actually unncessary