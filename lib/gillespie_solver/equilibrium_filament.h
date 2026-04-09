#pragma once
#include <memory>

#include "gillespie_solver.h"
#include "gillespie_states.h"
#include "rate_calculators.h"
#include "reactions.h"

class MonomerReservoirPolymerRate : public PolymerDependentRate, public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, float*) override;
};

class StartGrowth : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, float*) override;
};

class EqStartShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, float*) override;
};

class EqEndShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, float*) override;
};

class EquilibriumFilament : public GillespieSolver {
public:
    EquilibriumFilament();
    EquilibriumFilament(
        float on_rate_bottom, float off_rate_bottom,
        float frequency_factor = 1.0F,
        unsigned int gtp_reservoir = 0,
        bool monomer_lifetimes = false, std::string lifetime_filename = "gillespie_monomer_lifetimes.bin"
    );
    ~EquilibriumFilament();

    void populate_reactions(
        float on_rate_bottom, float off_rate_bottom,
        float frequency_factor,
        unsigned int gtp_reservoir,
        bool monomer_lifetimes, std::string lifetime_filename
    );
};