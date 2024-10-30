# include "test_reactions.h"

bool approximatelyEqualRel(double a, double b, double relEpsilon) {
    float diff = std::abs(a - b);
    float rs = (std::max(std::abs(a), std::abs(b)) * relEpsilon);
	return (std::abs(a - b) <= (std::max(std::abs(a), std::abs(b)) * relEpsilon));
};


int test_nucleation() {
    unsigned int n_monomers = 10;
    unsigned int n_gtp = 30;
    float rate = 0.F;

    DebugSolver dsolver{};
    // monomer reservoir, capper reservoir, gtp reservoir
    dsolver.gillespie_state = GillespieState(n_monomers, 20, n_gtp);
    dsolver.initialize_rng();

    // test monomer reservoir
    dsolver.add_reaction(
        std::make_unique<Nucleation>(
            std::make_unique<MonomerReservoir>(1.F)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_monomers; ii++){
        if (!dsolver.is_rate_equal(0, (float)(n_monomers-ii)/n_monomers)) {
            std::printf("Unexpected rate in Monomer Reservoir\n");
            return 0;
        }
        dsolver.step();
    }
    if (!dsolver.is_rate_equal(0, 0.F)) {
        std::printf("Unexpected non-zero rate in Monomer Reservoir\n");
        return 0;
    }
    if (
        dsolver.gillespie_state.polymers.size() != n_monomers ||
        dsolver.gillespie_state.n_gtp != n_monomers ||
        dsolver.gillespie_state.n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in Monomer Reservoir\n");
        return 0;
    }
    for (auto &polymer : dsolver.gillespie_state.polymers) {
        if (polymer.size() != 1) {
            std::printf("Unexpected polymer size in Monomer Reservoir\n");
            return 0;
        }
    }

    // remove old reaction
    if (!dsolver.remove_reaction(0)) {
        std::printf("Failed to remove Monomer Reservoir\n");
        return 0;
    }
    dsolver.gillespie_state = GillespieState(n_monomers, 20, n_gtp);

    // test gtp reservoir
    dsolver.add_reaction(
        std::make_unique<Nucleation>(
            std::make_unique<GTPReservoir>(1.F)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_gtp; ii++){
        if (!dsolver.is_rate_equal(0, (float)(n_gtp-ii)/n_gtp)) {
            std::printf("Unexpected rate in GTP Reservoir\n");
            return 0;
        }
        dsolver.step();
    }
    if (!dsolver.is_rate_equal(0, 0.F)) {
        std::printf("Unexpected non-zero rate in GTP Reservoir\n");
        return 0;
    }
    if (
        dsolver.gillespie_state.polymers.size() != n_gtp ||
        dsolver.gillespie_state.n_gtp != n_gtp ||
        dsolver.gillespie_state.n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in GTP Reservoir\n");
        return 0;
    }
    for (auto &polymer : dsolver.gillespie_state.polymers) {
        if (polymer.size() != 1) {
            std::printf("Unexpected polymer size after GTP Reservoir\n");
            return 0;
        }
    }

    // remove old reaction
    if (!dsolver.remove_reaction(0)) {
        std::printf("Failed to remove GTP Reservoir\n");
        return 0;
    }
    dsolver.gillespie_state = GillespieState(n_monomers, 20, n_gtp);

    // test monomer and gtp reservoir
    dsolver.add_reaction(
        std::make_unique<Nucleation>(
            std::make_unique<MonomerGTPReservoir>(1.F)
        )
    );

    // Test rates for multiple steps
    for(unsigned int ii=0; ii<n_monomers; ii++){
        if (!dsolver.is_rate_equal(
            0, 
            ((float)(n_monomers-ii)/n_monomers)*((float)(n_gtp-ii)/n_gtp)
        )) {
            std::printf("Unexpected rate in Monomer GTP Reservoir\n");
            return 0;
        }
        dsolver.step();
    }
    if (!dsolver.is_rate_equal(0, 0.F)) {
        std::printf("Unexpected non-zero rate in Monomer GTP Reservoir\n");
        return 0;
    }
    if (
        dsolver.gillespie_state.polymers.size() != n_monomers ||
        dsolver.gillespie_state.n_gtp != n_monomers ||
        dsolver.gillespie_state.n_gdp != 0
    ) {
        std::printf("Unexpected number of monomers in Monomer GTP Reservoir\n");
        return 0;
    }
    for (auto &polymer : dsolver.gillespie_state.polymers) {
        if (polymer.size() != 1) {
            std::printf("Unexpected polymer size in Monomer GTP Reservoir\n");
            return 0;
        }
    }

    return 1;
}

int test_hydrolysis() {
    return 1;
}

int test_addition() {
    return 1;
}

int test_capping() {
    return 1;
}