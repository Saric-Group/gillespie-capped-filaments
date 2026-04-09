#include "equilibrium_filament.h"

int MonomerReservoirPolymerRate::calculate_rate(BaseVState* gillespie_state, float* out_rate) {
    PolymerDependentRate::calculate_rate(gillespie_state, out_rate);
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int StartGrowth::react(BaseVState* gillespie_state, float* randnum) {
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

int EqStartShrinkage::react(BaseVState* gillespie_state, float* randum) {
    this->p_index = 0;
    
    while (this->p_index < gillespie_state->polymers.size()) {
        if (gillespie_state->polymers[this->p_index].size() > 2) {
            gillespie_state->shrink_start(this->p_index);
            return 1;
        } else {
            gillespie_state->denucleate(this->p_index);
            return 1;
        }
        this->p_index++;
    }
    return 0;
}

int EqEndShrinkage::react(BaseVState* gillespie_state, float* randnum) {
    this->p_index = 0;
    this->uncapped_counter = 0;

    randnum *= gillespie_state->polymers.size() - gillespie_state->n_cappers;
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
    }
    return 0;
}

// EquilibriumFilament constructor and initialization
EquilibriumFilament::EquilibriumFilament(
    float on_rate_bottom, float off_rate_bottom,
    float frequency_factor, 
    unsigned int gtp_reservoir,
    bool monomer_lifetimes, std::string lifetime_filename
) : GillespieSolver() {
    // Initialize state with GTP reservoir if provided
    if (monomer_lifetimes) {
        this->gillespie_state = new TimedGillespieState(0, 0, gtp_reservoir, lifetime_filename);
    } else {
        this->gillespie_state = new GillespieState(0, 0, gtp_reservoir);
    }

    // Initialize with a single filament dimer
    VPolymer polymer;
    polymer.monomers.push_back(0);  // GTP monomer
    polymer.monomers.push_back(0);  // GTP monomer
    polymer.n_gtp = 2;
    
    this->gillespie_state->polymers.push_back(polymer);
    this->gillespie_state->n_gtp = 2;

    // Add reactions
    this->populate_reactions(
        on_rate_bottom, off_rate_bottom,
        frequency_factor,
        gtp_reservoir,
        monomer_lifetimes, lifetime_filename
    );
}

EquilibriumFilament::EquilibriumFilament() : GillespieSolver() {
    this->gillespie_state = new GillespieState(0, 0, 0);
    VPolymer polymer;
    polymer.monomers.push_back(0);
    polymer.monomers.push_back(0);
    polymer.n_gtp = 2;
    this->gillespie_state->polymers.push_back(polymer);
    this->gillespie_state->n_gtp = 2;
}

void EquilibriumFilament::populate_reactions(
    float on_rate_bottom, float off_rate_bottom,
    float frequency_factor,
    unsigned int gtp_reservoir,
    bool monomer_lifetimes, std::string lifetime_filename
) {
    // Start binding only depends on number of filaments, caps cannot attach here
    std::unique_ptr<MonomerReservoirPolymerRate> top_binding_rate = 
        std::make_unique<MonomerReservoirPolymerRate>(on_rate_bottom * frequency_factor, frequency_factor);
    std::unique_ptr<StartGrowth> top_binding = 
        std::make_unique<StartGrowth>(std::move(top_binding_rate));
    this->add_reaction(std::move(top_binding));

    // Start shrinkage - should always be possible unless you're a dimer
    std::unique_ptr<PolymerDependentRate> top_unbinding_rate = 
        std::make_unique<PolymerDependentRate>(off_rate_bottom * frequency_factor);
    std::unique_ptr<StartShrinkage> top_unbinding = 
        std::make_unique<StartShrinkage>(std::move(top_unbinding_rate));
    this->add_reaction(std::move(top_unbinding));

    // End growth at buttom, regular reservoir-dependent reaction
    std::unique_ptr<MonomerReservoirUncapped> bottom_binding_rate = 
        std::make_unique<MonomerReservoirUncapped>(on_rate_bottom);
    std::unique_ptr<EndGrowth> bottom_binding = 
        std::make_unique<EndGrowth>(std::move(bottom_binding_rate));
    this->add_reaction(std::move(bottom_binding));

    // End unbinding, this can only happen for uncapped filaments 
    std::unique_ptr<UncappedEndRate> bottom_unbinding_rate = 
        std::make_unique<UncappedEndRate>(off_rate_bottom);
    std::unique_ptr<BottomUnbinding> bottom_unbinding = 
        std::make_unique<BottomUnbinding>(std::move(bottom_unbinding_rate));
    this->add_reaction(std::move(bottom_unbinding));
}

EquilibriumFilament::~EquilibriumFilament() {
}
