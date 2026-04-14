#pragma once
#include <memory>

#include "gillespie_solver.h"
#include "gillespie_states.h"
#include "rate_calculators.h"
#include "reactions.h"

class MonomerReservoirPolymerRate :  public BaseReservoirCalculator {
    public:
        MonomerReservoirPolymerRate(float rate) : BaseReservoirCalculator(rate) {};
        int calculate_rate(BaseVState*, float*) override;
};

class EqStartGrowth : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        EqStartGrowth(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, float*) override;
};

class EqStartShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
    public:
        EqStartShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, float*) override;
};

class EqEndShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        EqEndShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, float*) override;
};

class EquilibriumFilament : public GillespieSolver {
public:
    EquilibriumFilament() {};
    EquilibriumFilament(
        float addition_rate, float dissociation_rate,
        float wegner_multiplier = 10.0F,
        float capping_rate = 0.0F,
        unsigned int monomer_reservoir = 0, unsigned int capper_reservoir = 0,
        float poly_mono_fraction = 0.F,
        bool monomer_lifetimes = false, std::string lifetime_filename = "gillespie_monomer_lifetimes.bin"
    );
    ~EquilibriumFilament();

    void populate_reactions(
        float addition_rate, float dissociation_rate,
        float wegner_multiplier,
        float capping_rate,
        unsigned int monomer_reservoir, unsigned int capper_reservoir,
        float poly_mono_fraction,
        bool monomer_lifetimes, std::string lifetime_filename
    );
};

class EquilibriumFilamentFRAP : public EquilibriumFilament
{   
    private:
        int step_result;

    protected:
        float frap_time {0.F};
        long double time_since_last_frap {0.F};

    public:
        FRAPGillespieState* frap_state;

        EquilibriumFilamentFRAP(
            float addition_rate, float dissociation_rate,
            float wegner_multiplier = 10.0F,
            float capping_rate = 0.0F,
            unsigned int monomer_reservoir = 0, unsigned int capper_reservoir = 0,
            float poly_mono_fraction = 0.F,
            bool monomer_lifetimes = false, std::string lifetime_filename = "gillespie_monomer_lifetimes.bin",
            float frap_time=0.F
        ) : frap_time(frap_time) {
            this->frap_state = new FRAPGillespieState(
                monomer_reservoir, capper_reservoir,
                0.F, lifetime_filename
            );
            this->frap_state->fluorescent_monomers = 0;
            this->gillespie_state = static_cast<GillespieState*>(this->frap_state);

            // Add reactions
            this->populate_reactions(
                addition_rate, dissociation_rate,
                wegner_multiplier,
                capping_rate,
                monomer_reservoir, capper_reservoir,
                poly_mono_fraction,
                monomer_lifetimes, lifetime_filename
            );
        };

        int step() override {
            if (this->time_since_last_frap >= this->frap_time) {
                for (auto & flou_filament : this->frap_state->is_fluorescent) {
                    for (auto & is_fluo : flou_filament) {
                        is_fluo = 0;
                    }
                }
                this->frap_state->fluorescent_monomers = 0;
                this->time_since_last_frap = 0.F;
                this->frap_state->write_fluorescence();
                std::printf("FRAP event at time %.4f\n", static_cast<float>(this->frap_state->time));
            }
            
            this->step_result = GillespieSolver::step(); // sets this->dt
            this->time_since_last_frap += this->dt;
            return this->step_result;
        }
};