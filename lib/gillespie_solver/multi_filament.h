# pragma once
# include <memory>

# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "rate_calculators.h"
# include "reactions.h"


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