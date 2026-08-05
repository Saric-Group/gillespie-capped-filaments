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
        float hydrolysis_rate, float dissociation_rate, 
        float addition_rate, float capping_rate=0.F,
        float nucleation_rate=0.F, float denucleation_rate=0.F,
        unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0,
        float poly_mono_fraction=0.F, float sequestration_rate=0.F, float splitting_rate=0.F,
        unsigned int gtp_reservoir=0, float gtp_recovery_rate=0.F,
        bool second_order_start_growth=false,
        bool monomer_lifetimes=false, std::string lifetime_filename="gillespie_monomer_lifetimes.bin"
    );
    ~MultiFilament();

    void populate_reactions(
        float hydrolysis_rate, float dissociation_rate, 
        float addition_rate, float capping_rate, 
        float nucleation_rate, float denucleation_rate,
        unsigned int monomer_reservoir, unsigned int capper_reservoir,
        float poly_mono_fraction, float sequestration_rate, float splitting_rate,
        unsigned int gtp_reservoir, float gtp_recovery_rate,
        bool second_order_start_growth,
        bool monomer_lifetimes, std::string lifetime_filename
    );
};

class FRAPSolver : public MultiFilament
{   
    private:
        int step_result;

    protected:
        float frap_time {0.F};
        long double time_since_last_frap {0.F};

    public:
        FRAPGillespieState* frap_state;

        FRAPSolver(
            float hydrolysis_rate, float dissociation_rate, 
            float addition_rate, float capping_rate=0.F,
            float nucleation_rate=0.F, float denucleation_rate=0.F,
            unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0,
            float poly_mono_fraction=0.F, float sequestration_rate=0.F, float splitting_rate=0.F,
            unsigned int gtp_reservoir=0, float gtp_recovery_rate=0.F,
            bool second_order_start_growth=false,
            bool monomer_lifetimes=false, std::string lifetime_filename="gillespie_monomer_lifetimes.bin",
            float frap_time=0.F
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
                this->time_since_last_frap = 0.F;
                this->frap_state->write_fluorescence();
                std::printf("FRAP event at time %.4f\n", static_cast<float>(this->frap_state->time));
            }
            
            this->step_result = GillespieSolver::step(); // sets this->dt
            this->time_since_last_frap += this->dt;
            return this->step_result;
        }
};