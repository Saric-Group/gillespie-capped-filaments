# pragma once

# include <vector>
# include <random>
# include <memory>

# include "gillespie_states.h"
# include "reactions.h"
# include "printers.h"

// forward declaration of printer class
// this is necessary to avoid circular dependencies
class BasePrinter;

// solver class object
class GillespieSolver
{
protected:
    std::vector<double> rates;
    std::vector<std::unique_ptr<BaseReaction>> reactions;

    std::uniform_real_distribution<double> *uniform_dist;
    std::mt19937 * generator;

    // step variables
    double step_rate {0};
    double dt {0};
    double rate_sum {0};
    double r2 {0};
    double react_random_number {0};
public:
    unsigned int reaction_index {0};
    // Needs to be more precise to account for long simulations
    // where the timestep may be much smaller than the total time
    // This may need a more accurate solution, where eg. the steps are summed
    // in a subvariable until they reach a certain order of magnitude
    std::unique_ptr<BasePrinter> printer;

    GillespieSolver(){};
    virtual ~GillespieSolver();
    // having gillespie_state as a pointer to avoid propagating it to child classes where it could be of different class
    // it should now be passed to all functions by reference https://stackoverflow.com/questions/30905487/how-can-i-pass-stdunique-ptr-into-a-function
    BaseVState* gillespie_state;

    double get_dt(){return this->dt;};
    void initialize_rng(){
        std::random_device rd; this->generator = new std::mt19937(rd());
        this->uniform_dist = new std::uniform_real_distribution<double>(0, 1);
    };
    void initialize_rng(int seed){
        this->generator = new std::mt19937(seed);
        this->uniform_dist = new std::uniform_real_distribution<double>(0, 1);
    };
    void add_reaction(std::unique_ptr<BaseReaction>);
    // BaseVState& state(){return (BaseVState&)*gillespie_state;};
    virtual int step(); // defined virtual to allow possible overriding in child classes, eg. FRAPSolver
    int run(double t_max);
};