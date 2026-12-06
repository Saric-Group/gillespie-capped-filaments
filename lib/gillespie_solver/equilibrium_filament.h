#pragma once
#include <memory>

#include "gillespie_solver.h"
#include "gillespie_states.h"
#include "rate_calculators.h"
#include "reactions.h"

/// run_mode "equilibrium_filament": filaments without hydrolysis that grow and shrink at both ends, the minus end
/// slower by wegner_multiplier w. Reactions (docs/model.md): nucleation, minus-end growth, minus-end shrinkage,
/// plus-end growth, plus-end shrinkage, (capping).

/// k · N_fil · F / Ñ: minus-end growth.
class MonomerReservoirPolymerRate :  public BaseReservoirCalculator {
    public:
        MonomerReservoirPolymerRate(double rate) : BaseReservoirCalculator(rate) {};
        int calculate_rate(BaseVState*, double*) override;
};

/// A GTP monomer is added at the minus end of a random filament whose minus end is not a capper.
class EqStartGrowth : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        EqStartGrowth(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, double*) override;
};

/// A random filament loses its minus-end monomer; a dimer denucleates instead.
class EqStartShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
    public:
        EqStartShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, double*) override;
};

/// A random uncapped filament loses its plus-end monomer; a dimer denucleates instead.
class EqEndShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        EqEndShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, double*) override;
};

/// The equilibrium-filament solver; nucleation uses addition_rate.
class EquilibriumFilament : public GillespieSolver {
public:
    EquilibriumFilament() {};
    EquilibriumFilament(
        double addition_rate, double dissociation_rate,
        double wegner_multiplier = 10.0,
        double capping_rate = 0.0,
        unsigned int monomer_reservoir = 0, unsigned int capper_reservoir = 0,
        double poly_mono_fraction = 0.0,
        bool monomer_lifetimes = false, std::string lifetime_filename = "gillespie_monomer_lifetimes.bin"
    );
    ~EquilibriumFilament();

    void populate_reactions(
        double addition_rate, double dissociation_rate,
        double wegner_multiplier,
        double capping_rate,
        unsigned int monomer_reservoir, unsigned int capper_reservoir,
        double poly_mono_fraction,
        bool monomer_lifetimes, std::string lifetime_filename
    );
};

/// EquilibriumFilament with FRAP (frap_time > 0); bleaches like FRAPSolver.
class EquilibriumFilamentFRAP : public EquilibriumFilament
{   
    private:
        int step_result;

    protected:
        double frap_time {0.0};
        double time_since_last_frap {0.0};

    public:
        FRAPGillespieState* frap_state;

        EquilibriumFilamentFRAP(
            double addition_rate, double dissociation_rate,
            double wegner_multiplier = 10.0,
            double capping_rate = 0.0,
            unsigned int monomer_reservoir = 0, unsigned int capper_reservoir = 0,
            double poly_mono_fraction = 0.0,
            bool monomer_lifetimes = false, std::string lifetime_filename = "gillespie_monomer_lifetimes.bin",
            double frap_time=0.0
        ) : frap_time(frap_time) {
            this->frap_state = new FRAPGillespieState(
                monomer_reservoir, capper_reservoir,
                0.0, lifetime_filename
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
                this->time_since_last_frap = 0.0;
                this->frap_state->write_fluorescence();
                std::printf("FRAP event at time %.4f\n", static_cast<double>(this->frap_state->time));
            }
            
            this->step_result = GillespieSolver::step(); // sets this->dt
            this->time_since_last_frap += this->dt;
            return this->step_result;
        }
};