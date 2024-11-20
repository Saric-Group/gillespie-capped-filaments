# include "single_filament.h"

SingleFilamentGillespie::SingleFilamentGillespie(
    float hydrolysis_rate, float dissociation_rate, 
    float addition_rate, float capping_rate, 
    float reset_rate, 
    bool monomer_lifetimes, std::string lifetime_filename
) : GillespieSolver() {
    // Initialise state here
    if (monomer_lifetimes) {
        this->gillespie_state = new TimedGillespieState(lifetime_filename);
        std::vector<float> lifetimes(2, 0.F);
        ((TimedGillespieState*)this->gillespie_state)->lifetimes.push_back(std::vector<float>(2, 0.F));
    } else {
        this->gillespie_state = new GillespieState();
    };
    
    VPolymer polymer;
    polymer.monomers.push_back(0);
    polymer.monomers.push_back(0);
    polymer.n_gtp = 2;

    this->gillespie_state->polymers.push_back(polymer);
    this->gillespie_state->n_gtp = 2;
    
    std::unique_ptr<HydrolysisRate> hydrolysis_rate_calculator = std::make_unique<HydrolysisRate>(hydrolysis_rate);
    std::unique_ptr<Hydrolysis> hydrolysis = std::make_unique<Hydrolysis>(std::move(hydrolysis_rate_calculator));
    this->add_reaction(std::move(hydrolysis));

    std::unique_ptr<HydrolisedStartRate> hydrolised_start_rate = std::make_unique<HydrolisedStartRate>(dissociation_rate);
    std::unique_ptr<StartShrinkage> start_shrinkage = std::make_unique<StartShrinkage>(std::move(hydrolised_start_rate));
    this->add_reaction(std::move(start_shrinkage));

    std::unique_ptr<UncappedEndRate> uncapped_end_rate = std::make_unique<UncappedEndRate>(addition_rate);
    std::unique_ptr<EndGrowth> end_growth = std::make_unique<EndGrowth>(std::move(uncapped_end_rate));
    this->add_reaction(std::move(end_growth));

    if (capping_rate > 0.F) {
        std::unique_ptr<UncappedEndRate> uncapped_end_rate = std::make_unique<UncappedEndRate>(capping_rate);
        std::unique_ptr<EndCapping> end_capping = std::make_unique<EndCapping>(std::move(uncapped_end_rate));
        this->add_reaction(std::move(end_capping));
    }

    if (reset_rate <= 0.F) {reset_rate=dissociation_rate;};
    std::unique_ptr<ResetRate> reset_rate_calculator = std::make_unique<ResetRate>(reset_rate);
    std::unique_ptr<ResetState> reset_state = nullptr;
    if (monomer_lifetimes) {
        reset_state = std::make_unique<ResetTimedState>(std::move(reset_rate_calculator));
    } else {
        reset_state = std::make_unique<ResetState>(std::move(reset_rate_calculator));
    }
    this->add_reaction(std::move(reset_state));
};

SingleFilamentGillespie::~SingleFilamentGillespie() {
};