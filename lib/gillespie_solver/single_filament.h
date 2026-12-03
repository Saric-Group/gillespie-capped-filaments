# pragma once
# include <memory>

# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "rate_calculators.h"
# include "reactions.h"

class ResetRate : public BaseRateCalulator
{
public:
    using BaseRateCalulator::BaseRateCalulator;
    int calculate_rate(BaseVState* gillespie_state, double*out_rate) override {
        if (gillespie_state->polymers.size() == 1 && gillespie_state->polymers[0].monomers.size() == 1 && gillespie_state->polymers[0].monomers[0] == 2) {
            *out_rate = this->rate;
        } else {
            *out_rate = 0;
        };
        return 1;
    };
};

class ResetState : public BaseReaction
{
public:
    using BaseReaction::BaseReaction;
    int react(BaseVState* gillespie_state, double*randnum) override {
        gillespie_state->polymers[0].monomers[0] = 0;
        gillespie_state->polymers[0].monomers.push_back(0);
        gillespie_state->n_gtp = 2;
        gillespie_state->n_cappers = 0;
        gillespie_state->n_gdp = 0;
        gillespie_state->polymers[0].n_gtp = 2;
        gillespie_state->polymers[0].n_gdp = 0;
        return 1;
    };
};

class ResetTimedState : public ResetState
{
public:
    using ResetState::ResetState;
    int react(BaseVState* gillespie_state, double*randnum) override {
        ResetState::react(gillespie_state, randnum);
        ((TimedGillespieState*)gillespie_state)->lifetimes[0][0] = gillespie_state->time;
        ((TimedGillespieState*)gillespie_state)->lifetimes[0].push_back(gillespie_state->time);
        return 1;
    };
};

class SingleFilamentGillespie : public GillespieSolver
{
public:
    SingleFilamentGillespie(
        double hydrolysis_rate, double dissociation_rate, 
        double addition_rate, 
        double capping_rate=0.0, double reset_rate=0.0,
        bool monomer_lifetimes=false, std::string lifetime_filename="gillespie_monomer_lifetimes.bin"
    );
    ~SingleFilamentGillespie();
};