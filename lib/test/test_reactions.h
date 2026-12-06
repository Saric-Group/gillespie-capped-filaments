# pragma once
# include "reactions.h"
# include "rate_calculators.h"
# include "multi_filament.h"
# include "equilibrium_filament.h"
# include "single_filament.h"

bool approximatelyEqualRel(double a, double b, double relEpsilon);

class DebugSolver : public GillespieSolver {
public:
    double get_rate(unsigned int index){
        double rate{0.0};

        this->reactions[index]->rate_calculator->calculate_rate(
            this->gillespie_state, &rate
        );

        return rate;
    }
    int is_rate_equal(unsigned int index, double value) {
        double rate{0.0};

        this->reactions[index]->rate_calculator->calculate_rate(
            this->gillespie_state, &rate
        );

        return approximatelyEqualRel(rate, value, 1e-4);
    }
    int remove_reaction(unsigned int index) {
        if (index >= this->reactions.size()) {
            return 0;
        }
        this->reactions.erase(this->reactions.begin() + index);
        this->rates.erase(this->rates.begin() + index);
        return 1;
    }
    unsigned int count_state_in_polymer_index(unsigned int index, int state) {
        unsigned int count{0};
        for (int monomer : this->gillespie_state->polymers[index].monomers) {
            if (monomer == state) {
                count++;
            }
        }
        return count;
    }
};

int test_nucleation();
int test_hydrolysis();
int test_addition();
int test_capping();
int test_eq_start_shrinkage();
int test_single_filament_reset();
