# include "gillespie_solver.h"
# include "gillespie_states.h"
# include "reactions.h"
# include "rate_calculators.h"

int main() {
    GillespieSolver solver;
    
    GillespieState state;
    VPolymer polymer;
    polymer.monomers.push_back((0, 0, 0, 0, 0));

    state.polymers.push_back(polymer);
    solver.state = &state;

    HydrolysisRate hydrolysis_rate(0.1F);
    Hydrolysis hydrolysis(&hydrolysis_rate);
    solver.add_reaction(&hydrolysis);

    solver.initialize_rng();
    solver.run(100);
}