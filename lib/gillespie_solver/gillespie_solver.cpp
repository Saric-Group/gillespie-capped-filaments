# include <vector>
# include <random>
# include <iostream>
# include <fstream>

# include "gillespie_solver.h"
# include "reactions.h"
# include "gillespie_states.h"

GillespieSolver::~GillespieSolver(){
    if (this->generator != nullptr) {
        delete this->generator;
    }
    if (this->uniform_dist != nullptr) {
        delete this->uniform_dist;
    }
    if (this->gillespie_state != nullptr) {
        delete this->gillespie_state;
    }
};

void GillespieSolver::add_reaction(std::unique_ptr<BaseReaction> reaction) {
    this->reactions.emplace_back(std::move(reaction));
    this->rates.push_back(0);
}

int GillespieSolver::step() {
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
    if (this->step_rate == 0.0) {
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
        this->rate_sum += this->rates[i];
        if (this->r2<this->rate_sum) {
            this->reaction_index = i;
            break;
        }
    }
    // printf("Reaction index %u\n", reaction_index);

    // Perform reaction
    this->react_random_number = this->uniform_dist->operator()(*this->generator);
    if (this->react_random_number == 1.0) {
        // set to 0.0 if random number is accidentally endpoint
        // Apparently in most compilers there is a rare chance that the random number is 1
        // https://en.cppreference.com/w/cpp/numeric/random/uniform_real_distribution
        this->react_random_number = 0.0;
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
    this->gillespie_state->time += this->dt;
    return 1;
}

int GillespieSolver::run(double t_max) {
    if (this->printer == nullptr) {
        std::printf("Printer not set\nSetting default printer.\n");
        this->printer = std::make_unique<PrintGillespieState>();
    }

    while (this->gillespie_state->time < t_max) {
        if (! this->step()) {
            std::printf("Step failed for time %f\n", this->gillespie_state->time);
            return 0;
        }
        this->printer->print(this);
    }

    // Auxiliary functions to flush file streams
    // No idea why this does not work with destructors
    this->printer->finish();
    this->gillespie_state->finish();

    return 1;
}