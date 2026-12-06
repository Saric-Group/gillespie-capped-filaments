# pragma once
# include <memory>

# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "rate_calculators.h"
# include "reactions.h"


/// run_mode "multi_filament", the model of the paper: many filaments, a finite monomer pool and optional regulators.
///
/// The state is a GillespieState, or a TimedGillespieState with monomer_lifetimes. Arguments are the input keys of
/// the same name (docs/interface.md); main.cpp reads them and passes them on positionally, so a new key has to be
/// added here, in FRAPSolver and in main.cpp (checklist: docs/developer/extending.md).
class MultiFilament : public GillespieSolver
{
public:
    MultiFilament() {};
    MultiFilament(
        double hydrolysis_rate, double dissociation_rate, 
        double addition_rate, double capping_rate=0.0,
        double nucleation_rate=0.0, double denucleation_rate=0.0,
        unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0,
        double poly_mono_fraction=0.0, double sequestration_rate=0.0, double splitting_rate=0.0,
        unsigned int gtp_reservoir=0, double gtp_recovery_rate=0.0,
        bool second_order_start_growth=false,
        bool monomer_lifetimes=false, std::string lifetime_filename="gillespie_monomer_lifetimes.bin"
    );
    ~MultiFilament();

    /// Add the reactions in id order: nucleation, denucleation, hydrolysis, plus-end growth, minus-end shrinkage,
    /// then, only when switched on, minus-end growth, capping, sequestration, severing and GTP recovery. The rate
    /// calculator of each depends on which reservoirs are set. Zero nucleation, denucleation and GTP-recovery rates
    /// default to addition_rate, dissociation_rate and hydrolysis_rate.
    void populate_reactions(
        double hydrolysis_rate, double dissociation_rate, 
        double addition_rate, double capping_rate, 
        double nucleation_rate, double denucleation_rate,
        unsigned int monomer_reservoir, unsigned int capper_reservoir,
        double poly_mono_fraction, double sequestration_rate, double splitting_rate,
        unsigned int gtp_reservoir, double gtp_recovery_rate,
        bool second_order_start_growth,
        bool monomer_lifetimes, std::string lifetime_filename
    );
};

/// MultiFilament with FRAP (frap_time > 0): uses a FRAPGillespieState and, before the first step at least frap_time
/// after the previous bleach, clears every fluorescence flag and writes a FRAP entry with count 0. Always writes
/// the lifetime file, because FRAPGillespieState is a TimedGillespieState.
class FRAPSolver : public MultiFilament
{   
    private:
        int step_result;

    protected:
        double frap_time {0.0};
        double time_since_last_frap {0.0};

    public:
        FRAPGillespieState* frap_state;

        FRAPSolver(
            double hydrolysis_rate, double dissociation_rate, 
            double addition_rate, double capping_rate=0.0,
            double nucleation_rate=0.0, double denucleation_rate=0.0,
            unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0,
            double poly_mono_fraction=0.0, double sequestration_rate=0.0, double splitting_rate=0.0,
            unsigned int gtp_reservoir=0, double gtp_recovery_rate=0.0,
            bool second_order_start_growth=false,
            bool monomer_lifetimes=false, std::string lifetime_filename="gillespie_monomer_lifetimes.bin",
            double frap_time=0.0
        ) : frap_time(frap_time) {
            this->frap_state = new FRAPGillespieState(
                monomer_reservoir, capper_reservoir,
                gtp_reservoir, lifetime_filename
            );
            this->frap_state->fluorescent_monomers = 0;
            this->gillespie_state = static_cast<GillespieState*>(this->frap_state);

            this->populate_reactions(
                hydrolysis_rate, dissociation_rate, 
                addition_rate, capping_rate,
                nucleation_rate, denucleation_rate,
                monomer_reservoir, capper_reservoir,
                poly_mono_fraction, sequestration_rate, splitting_rate,
                gtp_reservoir, gtp_recovery_rate,
                second_order_start_growth,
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