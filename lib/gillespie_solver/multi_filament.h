# pragma once
# include <memory>

# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "rate_calculators.h"
# include "reactions.h"


class MultiFilament : public GillespieSolver 
{
public:
    ReservoirState *state;
    MultiFilament(
        float hydrolysis_rate, float dissociation_rate, 
        float addition_rate, float capping_rate=0.F,
        float nucleation_rate=0.F, float denucleation_rate=0.F,
        unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0,
        unsigned int gtp_reservoir=0
    );
    ~MultiFilament();
    ReservoirState& get_state(){return *this->state;};
    using GillespieSolver::initialize_rng;
    using GillespieSolver::add_reaction;
    using GillespieSolver::run;
};