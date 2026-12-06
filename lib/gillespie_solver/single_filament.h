# pragma once
# include <cstdio>
# include <memory>

# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "rate_calculators.h"
# include "reactions.h"

/// run_mode "single_filament": one filament without reservoirs, for benchmarks against analytical results.
/// Reactions: hydrolysis, minus-end shrinkage, plus-end growth, (capping), reset.
///
/// Minus-end shrinkage stops at length 2, and the capper counts towards the length, so a capped filament ends up as
/// [GDP, capper], where no other reaction is possible. The reset takes it from there: the last monomer dissociates at
/// the reset rate, the capper falls off with it, and the filament restarts as [GTP, GTP].

/// True if the state is the single filament [GDP, capper].
inline bool is_capped_gdp_dimer(BaseVState* gillespie_state) {
    return gillespie_state->polymers.size() == 1
        && gillespie_state->polymers[0].monomers.size() == 2
        && gillespie_state->polymers[0].monomers[0] == 1
        && gillespie_state->polymers[0].monomers[1] == 2;
};

/// k if the filament is [GDP, capper], else 0.
class ResetRate : public BaseRateCalulator
{
public:
    using BaseRateCalulator::BaseRateCalulator;
    int calculate_rate(BaseVState* gillespie_state, double*out_rate) override {
        *out_rate = is_capped_gdp_dimer(gillespie_state) ? this->rate : 0.0;
        return 1;
    };
};

/// From [GDP, capper]: release the GDP monomer (shrink_start, which also records its lifetime in a timed state),
/// drop the capper and restart the filament as [GTP, GTP].
class ResetState : public BaseReaction
{
public:
    using BaseReaction::BaseReaction;
    int react(BaseVState* gillespie_state, double*randnum) override {
        if (!is_capped_gdp_dimer(gillespie_state)) {
            std::printf("ResetState failed: filament is not [GDP, capper]\n");
            return 0;
        };
        gillespie_state->shrink_start(0);
        VPolymer& polymer = gillespie_state->polymers[0];
        polymer.monomers.assign(2, 0);
        polymer.n_gtp = 2;
        polymer.n_gdp = 0;
        gillespie_state->n_gtp = 2;
        gillespie_state->n_gdp = 0;
        gillespie_state->n_cappers = 0;
        return 1;
    };
};

/// ResetState that also restarts the binding times of the two new monomers (TimedGillespieState).
class ResetTimedState : public ResetState
{
public:
    using ResetState::ResetState;
    int react(BaseVState* gillespie_state, double*randnum) override {
        if (!ResetState::react(gillespie_state, randnum)) {
            return 0;
        };
        ((TimedGillespieState*)gillespie_state)->lifetimes[0].assign(2, gillespie_state->time);
        return 1;
    };
};

/// The single-filament solver; starts with one filament [GTP, GTP]. main.cpp passes reset_rate 0, which the
/// constructor replaces by dissociation_rate (the last monomer dissociates like any other).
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