# include "test_reactions.h"

bool approximatelyEqualRel(double a, double b, double relEpsilon) {
    // double diff = std::abs(a - b);
    // double rs = (std::max(std::abs(a), std::abs(b)) * relEpsilon);
	return (std::abs(a - b) <= (std::max(std::abs(a), std::abs(b)) * relEpsilon));
};


int test_nucleation() {
    unsigned int n_monomers = 10;
    unsigned int n_gtp = 30;

    DebugSolver dsolver{};
    // monomer reservoir, capper reservoir, gtp reservoir
    dsolver.gillespie_state = new GillespieState(n_monomers, 20, n_gtp);
    dsolver.initialize_rng();

    // test monomer reservoir
    dsolver.add_reaction(
        std::make_unique<Nucleation>(
            std::make_unique<MonomerReservoir>(1.0)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_monomers/2; ii++){
        if (!dsolver.is_rate_equal(0, (double)(n_monomers-ii*2)/n_monomers)) {
            std::printf("Unexpected rate in Monomer Reservoir\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in Monomer Reservoir\n");
        return 0;
    }
    if (
        dsolver.gillespie_state->polymers.size() != n_monomers/2 ||
        dsolver.gillespie_state->n_gtp != n_monomers ||
        dsolver.gillespie_state->n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in Monomer Reservoir\n");
        return 0;
    }
    for (auto &polymer : dsolver.gillespie_state->polymers) {
        if (polymer.size() != 2) {
            std::printf("Unexpected polymer size in Monomer Reservoir\n");
            return 0;
        }
    }

    // remove old reaction
    if (!dsolver.remove_reaction(0)) {
        std::printf("Failed to remove Monomer Reservoir\n");
        return 0;
    }
    dsolver.gillespie_state = new GillespieState(n_monomers, 20, n_gtp);

    // test gtp reservoir
    dsolver.add_reaction(
        std::make_unique<Nucleation>(
            std::make_unique<GTPReservoir>(1.0)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_gtp/2; ii++){
        if (!dsolver.is_rate_equal(0, (double)(n_gtp-ii*2)/n_gtp)) {
            std::printf("Unexpected rate in GTP Reservoir\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in GTP Reservoir\n");
        return 0;
    }
    if (
        dsolver.gillespie_state->polymers.size() != n_gtp/2 ||
        dsolver.gillespie_state->n_gtp != n_gtp ||
        dsolver.gillespie_state->n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in GTP Reservoir\n");
        return 0;
    }
    for (auto &polymer : dsolver.gillespie_state->polymers) {
        if (polymer.size() != 2) {
            std::printf("Unexpected polymer size after GTP Reservoir\n");
            return 0;
        }
    }

    // remove old reaction
    if (!dsolver.remove_reaction(0)) {
        std::printf("Failed to remove GTP Reservoir\n");
        return 0;
    }
    dsolver.gillespie_state = new GillespieState(n_monomers, 20, n_gtp);

    // test monomer and gtp reservoir
    dsolver.add_reaction(
        std::make_unique<Nucleation>(
            std::make_unique<MonomerGTPReservoir>(1.0)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_monomers/2; ii++){
        if (!dsolver.is_rate_equal(
            0, 
            ((double)(n_monomers-ii*2)/n_monomers)*((double)(n_gtp-ii*2)/n_gtp)
        )) {
            std::printf("Unexpected rate in Monomer GTP Reservoir\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in Monomer GTP Reservoir\n");
        return 0;
    }
    if (
        dsolver.gillespie_state->polymers.size() != n_monomers/2 ||
        dsolver.gillespie_state->n_gtp != n_monomers ||
        dsolver.gillespie_state->n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in Monomer GTP Reservoir\n");
        return 0;
    }
    for (auto &polymer : dsolver.gillespie_state->polymers) {
        if (polymer.size() != 2) {
            std::printf("Unexpected polymer size in Monomer GTP Reservoir\n");
            return 0;
        }
    }

    return 1;
}

int test_hydrolysis() {
    DebugSolver dsolver{};
    dsolver.initialize_rng();

    dsolver.add_reaction(
        std::make_unique<Hydrolysis>(
            std::make_unique<HydrolysisRate>(1.0)
        )
    );

    dsolver.gillespie_state = new GillespieState();

    // prep state with all GTP
    VPolymer polymer{};
    for (unsigned int ii=0; ii<100; ii++) {
        polymer.monomers.push_back(0);
    }
    polymer.n_gtp = 100;
    for(unsigned int ii=0; ii<100; ii++){
        dsolver.gillespie_state->polymers.push_back(polymer);
        dsolver.gillespie_state->n_gtp+=100;
    }

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<10000; ii++){
        if (!dsolver.is_rate_equal(0, (double)(10000-ii))) {
            std::printf("Unexpected rate in Hydrolysis\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in Hydrolysis\n");
        return 0;
    }

    // check state
    if (
        dsolver.gillespie_state->polymers.size() != 100 ||
        dsolver.gillespie_state->n_gtp != 0 ||
        dsolver.gillespie_state->n_gdp != 10000
    ) {
        std::printf("Unexpected number of monomers in Hydrolysis\n");
        return 0;
    }
    for (auto &polymer : dsolver.gillespie_state->polymers) {
        if (polymer.size() != 100) {
            std::printf("Unexpected polymer size in Hydrolysis\n");
            return 0;
        }
        if (polymer.n_gtp != 0) {
            std::printf("Unexpected number of GTP in Hydrolysis\n");
            return 0;
        }
        if (polymer.n_gdp != 100) {
            std::printf("Unexpected number of GDP in Hydrolysis\n");
            return 0;
        }
        for (auto &monomer : polymer.monomers) {
            if (monomer != 1) {
                std::printf("Monomer in Polymer not hydrolised after hydrolysis.\n");
                return 0;
            }
        }
    }
    return 1;
}

int test_addition() {
    unsigned int n_monomers = 60, n_gtp = 30, n_cappers = 20, n_polymers = 5;

    DebugSolver dsolver{};
    dsolver.initialize_rng();

    dsolver.gillespie_state = new GillespieState(n_monomers, n_cappers, n_gtp);
    Nucleation nucleator(std::make_unique<MonomerReservoir>(1.0));
    // nucleate 10 polymers
    for(unsigned int ii=0; ii<n_polymers; ii++){
        nucleator.react(dsolver.gillespie_state, nullptr);
    }

    dsolver.add_reaction(
        std::make_unique<EndGrowth>(
            std::make_unique<MonomerReservoirUncapped>(1.0)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_monomers-n_polymers*2; ii++){
        if (!dsolver.is_rate_equal(0, (double)n_polymers*(double)(n_monomers-ii-n_polymers*2)/n_monomers)) {
            std::printf("Unexpected rate in End Growth\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in End Growth\n");
        return 0;
    }
    if (
        dsolver.gillespie_state->polymers.size() != n_polymers ||
        dsolver.gillespie_state->n_gtp != n_monomers ||
        dsolver.gillespie_state->n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in End Growth\n");
        return 0;
    }
    for (unsigned int ii=0; ii<dsolver.gillespie_state->polymers.size(); ii++) {
        unsigned int n_gtp = dsolver.count_state_in_polymer_index(ii, 0);
        if (n_gtp != dsolver.gillespie_state->polymers[ii].n_gtp) {
            std::printf("Unexpected number of GTP in Monomer Reservoir End Growth\n");
            return 0;
        }
    }

    // remove old reaction
    if (!dsolver.remove_reaction(0)) {
        std::printf("Failed to remove End Growth\n");
        return 0;
    }
    dsolver.gillespie_state = new GillespieState(n_monomers, n_cappers, n_gtp);
    for (unsigned int ii=0; ii<n_polymers; ii++) {
        nucleator.react(dsolver.gillespie_state, nullptr);
    }

    dsolver.add_reaction(
        std::make_unique<EndGrowth>(
            std::make_unique<GTPReservoirUncapped>(1.0)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_gtp-n_polymers*2; ii++){
        if (!dsolver.is_rate_equal(0, (double)n_polymers*(double)(n_gtp-ii-n_polymers*2)/n_gtp)) {
            std::printf("Unexpected rate in GTP Reservoir End Growth\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in GTP Reservoir End Growth\n");
        return 0;
    }
    if (
        dsolver.gillespie_state->polymers.size() != n_polymers ||
        dsolver.gillespie_state->n_gtp != n_gtp ||
        dsolver.gillespie_state->n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in GTP Reservoir End Growth\n");
        return 0;
    }
    for (unsigned int ii=0; ii<dsolver.gillespie_state->polymers.size(); ii++) {
        unsigned int n_gtp = dsolver.count_state_in_polymer_index(ii, 0);
        if (n_gtp != dsolver.gillespie_state->polymers[ii].n_gtp) {
            std::printf("Unexpected number of GTP in GTP Reservoir End Growth\n");
            return 0;
        }
    }

    // remove old reaction
    if (!dsolver.remove_reaction(0)) {
        std::printf("Failed to remove GTP Reservoir End Growth\n");
        return 0;
    }
    dsolver.gillespie_state = new GillespieState(n_monomers, n_cappers, n_gtp);
    for (unsigned int ii=0; ii<n_polymers; ii++) {
        nucleator.react(dsolver.gillespie_state, nullptr);
    }

    dsolver.add_reaction(
        std::make_unique<EndGrowth>(
            std::make_unique<MonomerGTPReservoirUncapped>(1.0)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_gtp-n_polymers*2; ii++){
        if (!dsolver.is_rate_equal(
            0, 
            (double)n_polymers*(double)(n_monomers-ii-n_polymers*2)/n_monomers*(double)(n_gtp-ii-n_polymers*2)/n_gtp
        )) {
            std::printf("Unexpected rate in Monomer GTP Reservoir End Growth\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in Monomer GTP Reservoir End Growth\n");
        return 0;
    }
    if (
        dsolver.gillespie_state->polymers.size() != n_polymers ||
        dsolver.gillespie_state->n_gtp != n_gtp ||
        dsolver.gillespie_state->n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in Monomer GTP Reservoir End Growth\n");
        return 0;
    }
    for (unsigned int ii=0; ii<dsolver.gillespie_state->polymers.size(); ii++) {
        unsigned int n_gtp = dsolver.count_state_in_polymer_index(ii, 0);
        if (n_gtp != dsolver.gillespie_state->polymers[ii].n_gtp) {
            std::printf("Unexpected number of GTP in Monomer GTP Reservoir End Growth\n");
            return 0;
        }
    }

    return 1;
}

int test_capping() {
    unsigned int n_monomers = 160, n_gtp = 130, n_cappers = 3, n_polymers = 10;

    DebugSolver dsolver{};
    dsolver.initialize_rng();

    dsolver.gillespie_state = new GillespieState(n_monomers, n_cappers, n_gtp);

    // Prepare State
    // make a polymer with 10 monomers
    VPolymer len_ten_polymer{};
    for (unsigned int ii=0; ii<10; ii++) {
        len_ten_polymer.monomers.push_back(0);
    }
    len_ten_polymer.n_gtp = 10;

    // add ten length ten polymers
    for(unsigned int ii=0; ii<n_polymers; ii++){
        dsolver.gillespie_state->polymers.push_back(len_ten_polymer);
        dsolver.gillespie_state->n_gtp+=10;
    }

    dsolver.add_reaction(
        std::make_unique<EndCapping>(
            std::make_unique<CapperReservoirUncapped>(1.0)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_cappers; ii++){
        if (!dsolver.is_rate_equal(0, (double)(n_polymers-ii)*(double)(n_cappers-ii)/n_cappers)) {
            std::printf("Unexpected rate in End Capping limited by cappers\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in End Capping limited by cappers\n");
        return 0;
    }

    // reset state
    n_cappers = n_polymers + n_cappers;
    dsolver.gillespie_state = new GillespieState(n_monomers, n_cappers, n_gtp);
    for(unsigned int ii=0; ii<n_polymers; ii++){
        dsolver.gillespie_state->polymers.push_back(len_ten_polymer);
        dsolver.gillespie_state->n_gtp+=10;
    }

    for(unsigned int ii=0; ii<n_polymers; ii++){
        if (!dsolver.is_rate_equal(0, (double)(n_polymers-ii)*(double)(n_cappers-ii)/(n_cappers))) {
            std::printf("Unexpected rate in End Capping limited by polymers\n");
            return 0;
        }
        if(!dsolver.step()){
            return 0;
        }
    }
    if (!dsolver.is_rate_equal(0, 0.0)) {
        std::printf("Unexpected non-zero rate in End Capping limited by polymers\n");
        return 0;
    }

    // reset state
    n_cappers = n_polymers;
    dsolver.gillespie_state = new GillespieState(n_monomers, n_cappers, n_gtp);
    for(unsigned int ii=0; ii<n_polymers; ii++){
        dsolver.gillespie_state->polymers.push_back(len_ten_polymer);
        dsolver.gillespie_state->n_gtp+=10;
    }

    // add hydrolysis, shrinkage and denucleation reactions
    dsolver.add_reaction(
        std::make_unique<Hydrolysis>(
            std::make_unique<HydrolysisRate>(0.01)
        )
    );
    dsolver.add_reaction(
        std::make_unique<StartShrinkage>(
            std::make_unique<HydrolisedStartRate>(0.1)
        )
    );
    dsolver.add_reaction(
        std::make_unique<Denucleation>(
            std::make_unique<DenucleationRate>(0.1)
        )
    );

   
    unsigned int n_steps_max = 0;
    n_steps_max += n_polymers*10; // hydrolise all polymers
    n_steps_max += n_polymers*9; // shrink all polymers
    n_steps_max += n_polymers; // capping
    n_steps_max += n_polymers; // denucleate all polymers
    unsigned int n_steps_min = 0;
    n_steps_min += n_polymers*9; // hydrolise all polymers
    n_steps_min += n_polymers*9; // shrink all polymers
    n_steps_min += n_polymers; // capping
    n_steps_min += n_polymers; // denucleate all polymers

    // Run system until all polymers are gone
    unsigned int istep = 0;
    for(istep=0; istep<n_steps_max; istep++){
        if(!dsolver.step()){
            break;
        }
    }
    if (istep > n_steps_max) {
        std::printf("Too many steps to depolymerise filaments.\n");
        return 0;
    }
    if (istep < n_steps_min) {
        std::printf("Too few steps to depolymerise filaments.\n");
        return 0;
    }
    if(
        !dsolver.gillespie_state->polymers.empty() ||
        dsolver.gillespie_state->n_gtp != 0 ||
        dsolver.gillespie_state->n_gdp != 0 ||
        dsolver.gillespie_state->n_cappers != 0
    ){
        std::printf("State is not fully empty when it should be\n");
        return 0;
    }
    for(unsigned int ii=0; ii<4; ii++){
        if(!dsolver.is_rate_equal(ii, 0.0)){
            std::printf("Rate not zero in empty state\n");
            return 0;
        }
    }

    return 1;
}

int test_eq_start_shrinkage() {
    // regression test: EqStartShrinkage used to always act on polymer 0
    GillespieState state(100, 0, 0);
    for (unsigned int p = 0; p < 3; p++) {
        state.polymers.push_back(VPolymer());
        for (unsigned int m = 0; m < 5; m++) {
            state.polymers.back().monomers.push_back(1);
        }
        state.polymers.back().n_gdp = 5;
        state.n_gdp += 5;
    }
    EqStartShrinkage shrinkage(std::make_unique<PolymerDependentRate>(1.0));

    // random number r picks polymer floor(r * n_polymers)
    const double randnums[3] = {0.1, 0.5, 0.9};
    for (unsigned int p = 0; p < 3; p++) {
        double r = randnums[p];
        if (!shrinkage.react(&state, &r)) {
            std::printf("EqStartShrinkage react failed\n");
            return 0;
        }
        if (state.polymers[p].size() != 4) {
            std::printf("EqStartShrinkage did not shrink polymer %u\n", p);
            return 0;
        }
    }
    for (auto &polymer : state.polymers) {
        if (polymer.size() != 4) {
            std::printf("EqStartShrinkage shrank a polymer more than once\n");
            return 0;
        }
    }

    // dimers denucleate instead of shrinking
    GillespieState dimer_state(100, 0, 0);
    dimer_state.nucleate();
    double r = 0.0;
    if (!shrinkage.react(&dimer_state, &r) || !dimer_state.polymers.empty() || dimer_state.n_gtp != 0) {
        std::printf("EqStartShrinkage did not denucleate a dimer\n");
        return 0;
    }
    return 1;
}

/// Counts the steps whose reaction was `reaction_id`; writes nothing.
class CountingPrinter : public BasePrinter {
public:
    unsigned int reaction_id;
    unsigned int count {0};
    CountingPrinter(unsigned int reaction_id) : reaction_id(reaction_id) {};
    void print(GillespieSolver* solver) override {
        if (solver->reaction_index == this->reaction_id) {this->count++;}
    };
    void finish() override {};
};

int test_single_filament_reset() {
    // regression test: the reset used to require a lone capper, which shrinkage never produces, so a capped
    // single_filament run stopped with "No reactions possible" at [GDP, capper]
    GillespieState state;
    state.polymers.push_back(VPolymer());
    state.polymers[0].monomers = {1, 2};
    state.polymers[0].n_gdp = 1;
    state.n_gdp = 1;
    state.n_cappers = 1;

    ResetState reset(std::make_unique<ResetRate>(2.0));
    double rate {0.0};
    reset.rate_calculator->calculate_rate(&state, &rate);
    if (!approximatelyEqualRel(rate, 2.0, 1e-12)) {
        std::printf("ResetRate is %f for [GDP, capper], expected 2\n", rate);
        return 0;
    }
    double r = 0.5;
    if (!reset.react(&state, &r)) {
        return 0;
    }
    if (state.polymers.size() != 1 || state.polymers[0].monomers != std::vector<int>({0, 0})
        || state.n_gtp != 2 || state.n_gdp != 0 || state.n_cappers != 0
        || state.polymers[0].n_gtp != 2 || state.polymers[0].n_gdp != 0) {
        std::printf("ResetState did not restart the filament as [GTP, GTP]\n");
        return 0;
    }
    reset.rate_calculator->calculate_rate(&state, &rate);
    if (rate != 0.0) {
        std::printf("ResetRate is %f for [GTP, GTP], expected 0\n", rate);
        return 0;
    }
    if (reset.react(&state, &r)) {
        std::printf("ResetState reacted on [GTP, GTP]\n");
        return 0;
    }

    // a capped run goes through many resets instead of stopping
    SingleFilamentGillespie solver(1.0, 2.0, 1.0, 0.5);
    solver.initialize_rng(1);
    const unsigned int reset_id = 4;  // hydrolysis, shrinkage, growth, capping, reset
    solver.printer = std::make_unique<CountingPrinter>(reset_id);
    if (!solver.run(200.0)) {
        std::printf("capped single_filament run failed\n");
        return 0;
    }
    unsigned int n_resets = ((CountingPrinter*)solver.printer.get())->count;
    if (n_resets < 5) {
        std::printf("capped single_filament run reset only %u times\n", n_resets);
        return 0;
    }
    return 1;
}
