# include "single_filament.h"
# include "multi_filament.h"

# include <string>

int main() {
    std::string run_mode = "single_filament";

    if (run_mode == "single_filament") {
        float hydrolysis_rate = 5.0e-2F; // rate of GTP hydrolysis
        float addition_rate = 2.0e1F*hydrolysis_rate; // rate of GTP monomer attachment
        float dissociation_rate = 4.0e1F*hydrolysis_rate; // rate of GDP monomer detachment
        float f = 0.0F; // fraction of cappers

        float sim_time = 5e4F/hydrolysis_rate; // 5e5/k_h # as in SI

        SingleFilamentGillespie sv_solver(
            hydrolysis_rate, dissociation_rate,
            addition_rate, f*addition_rate
        );
        sv_solver.initialize_rng(123);

        if (! sv_solver.run(sim_time)) {
            printf("Simulation failed on run.\n");
            return 1;
        };
        printf("Ran single filamet simulation\n");
        printf("GTP: %d\n", sv_solver.state().n_gtp);
        printf("GDP: %d\n", sv_solver.state().n_gdp);

        return 0;
    } else if (run_mode == "multi_filament"){
        float hydrolysis_rate = 5.0e-2F; // rate of GTP hydrolysis
        float addition_rate = 2.0e1F*hydrolysis_rate; // rate of GTP monomer attachment
        float dissociation_rate = 4.0e1F*hydrolysis_rate; // rate of GDP monomer detachment

        unsigned int monomer_reservoir = 10000;
        unsigned int gtp_reservoir = 10000;
        unsigned int capper_reservoir = 100;

        float sim_time = 5e3F/hydrolysis_rate; // 5e5/k_h # as in SI

        MultiFilament sv_solver(
            hydrolysis_rate, dissociation_rate,
            addition_rate, monomer_reservoir=monomer_reservoir, 
            gtp_reservoir=gtp_reservoir, capper_reservoir=capper_reservoir
        );
        sv_solver.initialize_rng(123);

        if (! sv_solver.run(sim_time)) {
            printf("Simulation failed on run.\n");
            return 1;
        };
        printf("Ran multi filament simulation\n");
        printf("Polymers: %d\n", (int)sv_solver.state->polymers.size());
        printf("GTP: %d\n", sv_solver.state->n_gtp);
        printf("GDP: %d\n", sv_solver.state->n_gdp);
        printf("Cappers: %d\n", sv_solver.state->n_cappers);
        return 0;
    } else {
        printf("Unknown run mode\n");
        return 1;
    }
    
}