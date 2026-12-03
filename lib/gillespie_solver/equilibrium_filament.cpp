#include "equilibrium_filament.h"

int MonomerReservoirPolymerRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*gillespie_state->polymers.size();
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int EqStartGrowth::react(BaseVState* gillespie_state, double* randnum) {
    this->p_index = 0;
    this->uncapped_counter = 0;

    // number of available sites for growth
    *randnum *= gillespie_state->polymers.size(); // - gillespie_state->n_cappers;
    while (this->p_index < gillespie_state->polymers.size()) {
        if (gillespie_state->polymers[this->p_index].monomers.front() != 2) {
            this->uncapped_counter++;
            if (*randnum < this->uncapped_counter) {
                gillespie_state->grow_start(this->p_index);
                return 1;
            }
        }
        this->p_index++;
    }
    std::printf("StartGrowth failed\n");
    std::printf("randnum: %f, uncapped_counter: %d, polymer size: %lu, n_cappers: %d\n", *randnum, this->uncapped_counter, gillespie_state->polymers.size(), gillespie_state->n_cappers);
    return 0;
}

int EqStartShrinkage::react(BaseVState* gillespie_state, double* randnum) {
    // every polymer can lose a monomer at its start (rate: PolymerDependentRate),
    // so pick one uniformly; dimers fall apart (denucleation) instead of shrinking
    if (gillespie_state->polymers.empty()) {
        std::printf("EqStartShrinkage failed: no polymers\n");
        return 0;
    }
    *randnum *= gillespie_state->polymers.size();
    this->p_index = static_cast<unsigned int>(*randnum);
    if (this->p_index >= gillespie_state->polymers.size()) {
        // guard against double rounding at the upper end
        this->p_index = gillespie_state->polymers.size() - 1;
    }

    if (gillespie_state->polymers[this->p_index].size() > 2) {
        gillespie_state->shrink_start(this->p_index);
    } else {
        gillespie_state->denucleate(this->p_index);
    }
    return 1;
}

int EqEndShrinkage::react(BaseVState* gillespie_state, double* randnum) {
    this->p_index = 0;
    this->uncapped_counter = 0;

    *randnum *= gillespie_state->polymers.size() - gillespie_state->n_cappers;
    while (this->p_index < gillespie_state->polymers.size()) {
        if (gillespie_state->polymers[this->p_index].monomers.back() != 2) {
            this->uncapped_counter++;
            if (*randnum < this->uncapped_counter) {
                if (gillespie_state->polymers[this->p_index].size() > 2) {
                    gillespie_state->shrink_end(this->p_index);
                    return 1;
                } else {
                    gillespie_state->denucleate(this->p_index);
                    return 1;
                }
            }
        }
        this->p_index++;
    }
    return 0;
}

// EquilibriumFilament constructor and initialization
EquilibriumFilament::EquilibriumFilament(
    double addition_rate, double dissociation_rate,
    double wegner_multiplier, 
    double capping_rate, 
    unsigned int monomer_reservoir, unsigned int capper_reservoir,
    double poly_mono_fraction,
    bool monomer_lifetimes, std::string lifetime_filename
) : GillespieSolver() {
    // Initialize state with GTP reservoir if provided
    if (monomer_lifetimes) {
        this->gillespie_state = new TimedGillespieState(
            monomer_reservoir, capper_reservoir, 0, lifetime_filename
        );
    } else {
        this->gillespie_state = new GillespieState(monomer_reservoir, capper_reservoir, 0);
    }

    // Add reactions
    this->populate_reactions(
        addition_rate, dissociation_rate,
        wegner_multiplier,
        capping_rate,
        monomer_reservoir, capper_reservoir,
        poly_mono_fraction,
        monomer_lifetimes, lifetime_filename
    );
}

void EquilibriumFilament::populate_reactions(
    double addition_rate, double dissociation_rate,
    double wegner_multiplier,
    double capping_rate, 
    unsigned int monomer_reservoir, unsigned int capper_reservoir,
    double poly_mono_fraction,
    bool monomer_lifetimes, std::string lifetime_filename
) {
    double start_growth_rate = addition_rate / wegner_multiplier;
    double end_shrinkage_rate = dissociation_rate / wegner_multiplier;
    
    // Nucleation only dependent on reservoir
    std::unique_ptr<BaseRateCalulator> nucleation_rate_calculator;
    if (poly_mono_fraction != 0.0) {
            nucleation_rate_calculator = std::make_unique<MonomerReservoirSecondOrder>(addition_rate, poly_mono_fraction);
    } else {
        nucleation_rate_calculator = std::make_unique<MonomerReservoir>(addition_rate);
    }
    std::unique_ptr<Nucleation> nucleation = std::make_unique<Nucleation>(std::move(nucleation_rate_calculator));
    this->add_reaction(std::move(nucleation));

    // Denucleation is not added explicitely, it is handled by shrinkages

    // Start binding only depends on number of filaments, caps cannot attach here
    std::unique_ptr<MonomerReservoirPolymerRate> top_binding_rate = 
        std::make_unique<MonomerReservoirPolymerRate>(start_growth_rate);
    std::unique_ptr<EqStartGrowth> top_binding = 
        std::make_unique<EqStartGrowth>(std::move(top_binding_rate));
    this->add_reaction(std::move(top_binding));

    // Start shrinkage - should always be possible, unless you're a dimer
    std::unique_ptr<PolymerDependentRate> top_unbinding_rate = 
        std::make_unique<PolymerDependentRate>(dissociation_rate);
    std::unique_ptr<EqStartShrinkage> top_unbinding = 
        std::make_unique<EqStartShrinkage>(std::move(top_unbinding_rate));
    this->add_reaction(std::move(top_unbinding));

    // End growth at bottom, regular reservoir-dependent reaction
    std::unique_ptr<MonomerReservoirUncapped> bottom_binding_rate = 
        std::make_unique<MonomerReservoirUncapped>(addition_rate);
    std::unique_ptr<EndGrowth> bottom_binding = 
        std::make_unique<EndGrowth>(std::move(bottom_binding_rate));
    this->add_reaction(std::move(bottom_binding));

    // End unbinding, this can only happen for uncapped filaments
    std::unique_ptr<UncappedEndRate> bottom_unbinding_rate = 
        std::make_unique<UncappedEndRate>(end_shrinkage_rate);
    // Also handle denucleation in this reaction, 
    // since if the filament is reduced to a dimer it should be removed
    std::unique_ptr<EqEndShrinkage> bottom_unbinding = 
        std::make_unique<EqEndShrinkage>(std::move(bottom_unbinding_rate));
    this->add_reaction(std::move(bottom_unbinding));

    // add capping if required
    if (capping_rate) {
        std::unique_ptr<BaseRateCalulator> capping_rate_calculator;
        if (capper_reservoir) {
            capping_rate_calculator = std::make_unique<CapperReservoirUncapped>(capping_rate);
        } else {
            capping_rate_calculator = std::make_unique<ConstantRateCalculator>(capping_rate);
        }
        std::unique_ptr<EndCapping> capping = std::make_unique<EndCapping>(std::move(capping_rate_calculator));
        this->add_reaction(std::move(capping));
    }
}

EquilibriumFilament::~EquilibriumFilament() {
}
