# pragma once
/// Gillespie direct method: the base class of every run mode (single_filament.h, multi_filament.h,
/// equilibrium_filament.h). A run mode fills `reactions` (via add_reaction) and sets `gillespie_state`; main.cpp
/// seeds the generator, sets the printer and calls run(). Developer overview: docs/developer/solver.md.

# include <vector>
# include <random>
# include <memory>

# include "gillespie_states.h"
# include "reactions.h"
# include "printers.h"

// forward declaration of printer class
// this is necessary to avoid circular dependencies
class BasePrinter;

/// Owns the reactions, the state and the printer and advances the state one reaction at a time.
///
/// The position of a reaction in `reactions` is its id, written to gillespie_process.bin every step; the order of
/// add_reaction calls is therefore part of the output format (docs/model.md lists it per run mode).
class GillespieSolver
{
protected:
    std::vector<double> rates;  ///< total rate of each reaction in the current step, parallel to `reactions`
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
    unsigned int reaction_index {0};  ///< id of the reaction chosen in the last step
    /// Writes the output after every step (see printers.h). run() installs the standard printer if none is set.
    std::unique_ptr<BasePrinter> printer;

    GillespieSolver(){};
    virtual ~GillespieSolver();
    /// The state, owned by the solver (deleted in the destructor). A raw base pointer so that each run mode can use
    /// its own state class (GillespieState, TimedGillespieState, FRAPGillespieState).
    BaseVState* gillespie_state;

    double get_dt(){return this->dt;};  ///< time step of the last step
    /// Seed the Mersenne Twister from std::random_device (not used by main.cpp, which always passes rng_seed).
    void initialize_rng(){
        std::random_device rd; this->generator = new std::mt19937(rd());
        this->uniform_dist = new std::uniform_real_distribution<double>(0, 1);
    };
    /// Seed the Mersenne Twister with `seed` (the input key rng_seed). Must be called before step().
    void initialize_rng(int seed){
        this->generator = new std::mt19937(seed);
        this->uniform_dist = new std::uniform_real_distribution<double>(0, 1);
    };
    /// Append a reaction; its id is its position.
    void add_reaction(std::unique_ptr<BaseReaction>);
    /// One Gillespie step: recompute every rate, draw dt = -ln(u)/sum(rates), choose a reaction with probability
    /// rate/sum and let it react with a third uniform number, then advance the state's time by dt.
    /// Returns 0 if no reaction is possible (all rates 0) or the chosen reaction fails; the run then stops.
    /// Virtual so that FRAP solvers can bleach before the step.
    virtual int step();
    /// Step until the state's time reaches t_max, calling the printer after every step, then close all output
    /// files (printer->finish(), gillespie_state->finish()). Returns 0 if a step failed.
    int run(double t_max);
};