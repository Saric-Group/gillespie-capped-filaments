# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "reactions.h"
# include "rate_calculators.h"
# include <memory>

int main() {
    GillespieSolver solver;
    
    GillespieState state;
    VPolymer polymer;
    for (int i=0; i<100; i++) {
        polymer.monomers.push_back(0);
    };
    polymer.n_gtp = 100;

    state.polymers.push_back(polymer);
    state.n_gtp = 100;
    solver.state = &state;

    std::unique_ptr<HydrolysisRate> hydrolysis_rate = std::make_unique<HydrolysisRate>(0.1F);
    std::unique_ptr<Hydrolysis> hydrolysis = std::make_unique<Hydrolysis>(std::move(hydrolysis_rate));
    solver.add_reaction(std::move(hydrolysis));

    solver.initialize_rng();
    solver.run(100);
    printf("Ran simulation\n");
    printf("GTP: %d\n", state.n_gtp);
    printf("GDP: %d\n", state.n_gdp);
    return 0;
}