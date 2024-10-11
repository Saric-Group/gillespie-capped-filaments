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
    int calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float*out_rate) override {
        if (gillespie_state->polymers.size() == 1 && gillespie_state->polymers[0].monomers.size() == 1 && gillespie_state->polymers[0].monomers[0] == 2) {
            *out_rate = 1;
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
    int react(std::unique_ptr<GillespieState>& gillespie_state, float*randnum) override {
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

class SingleFilamentGillespie : public GillespieSolver<GillespieState>
{
public:
    SingleFilamentGillespie(float hydrolysis_rate, float dissociation_rate, float addition_rate, float capping_rate=0.F, float reset_rate=0.F);
    ~SingleFilamentGillespie();
};