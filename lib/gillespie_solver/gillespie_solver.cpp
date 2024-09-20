# include <vector>
# include <random>
# include <iostream>

# include "gillespie_solver.h"
# include "reactions.h"
# include "gillespie_states.h"

void GillespieSolver::add_reaction(BaseReaction *reaction, BaseRateCalulator *rate_calculator) {
    this->reactions.push_back(*reaction);
    this->rate_calculators.push_back(*rate_calculator);
}

int GillespieSolver::step() {
    // Calculate total reaction rate
    this->step_rate = 0;
    for (int i = 0; i < this->reactions.size(); i++) {
        if (! this->rate_calculators[i].calculate_rate(this->state, &(this->rates[i])));
            printf("Rate calculation failed at index %d\n", i);
            return 0;
        this->step_rate += rates[i];
    }

    // Generate time step
    this->dt = -std::log(this->uniform_dist->operator()(*this->generator)) / this->step_rate;
    
    // Determine which reaction will occur
    this->reaction_index = 0;
    this->rate_sum = 0;
    this->r2 = this->uniform_dist->operator()(*this->generator)*this->step_rate;
    for (int i = 0; i < this->reactions.size(); i++) {
        rate_sum += this->rates[i];
        if (r2<rate_sum) {
            reaction_index = i;
            break;
        }
    }

    // Perform reaction
    this->react_random_number = this->uniform_dist->operator()(*this->generator);
    if (! this->reactions[reaction_index].react(this->state, &this->react_random_number)) {
        std::printf("Reaction failed\nReaction rates\n");
        for (int i = 0; i < this->reactions.size(); i++) {
            std::printf("%f\n", this->rates[i]);
        }
        std::printf("Rate sum: %f\n", rate_sum);
        std::printf("Reaction index: %d\n", reaction_index);
        return 0;
    }
    this->time += dt;
    return 1;
}

int GillespieSolver::run(float t_max) {
    while (this->time < t_max) {
        this->step();
    }
    return 1;
}