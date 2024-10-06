# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "reactions.h"
# include "single_filament.h"
# include "rate_calculators.h"
# include <memory>

int main() {
    SingleFilamentGillespie sv_solver(
        0.01F, 1.F, 0.8F, 0.1F
    );
    sv_solver.initialize_rng(123);
    sv_solver.run(100);
    printf("Ran simulation\n");
    printf("GTP: %d\n", sv_solver.state->n_gtp);
    printf("GDP: %d\n", sv_solver.state->n_gdp);
    return 0;
}