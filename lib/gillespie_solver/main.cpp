# include "single_filament.h"

int main() {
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
    printf("Ran simulation\n");
    printf("GTP: %d\n", sv_solver.state->n_gtp);
    printf("GDP: %d\n", sv_solver.state->n_gdp);
    return 0;
}