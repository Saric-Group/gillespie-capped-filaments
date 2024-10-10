# include "multi_filament.h"

MultiFilament::MultiFilament(
    float hydrolysis_rate, float dissociation_rate, 
    float addition_rate, float capping_rate, 
    float nucleation_rate, float denucleation_rate,
    unsigned int monomer_reservoir, unsigned int capper_reservoir,
    unsigned int gtp_reservoir
) : GillespieSolver() {
    this->get_state() = ReservoirState(monomer_reservoir, capper_reservoir, gtp_reservoir);

    if (nucleation_rate < 0.F) {nucleation_rate = addition_rate;};
    if (denucleation_rate < 0.F) {denucleation_rate = dissociation_rate;};

    // nucleation
    std::unique_ptr<BaseRateCalulator> nucleation_rate_calculator;
    if (monomer_reservoir && gtp_reservoir) {
        auto nucleation_rate_calculator = std::move(std::make_unique<MonomerGTPReservoir>(nucleation_rate));
    } else if (monomer_reservoir) {
        auto nucleation_rate_calculator = std::make_unique<MonomerReservoir>(nucleation_rate);
    } else if (gtp_reservoir) {
        auto nucleation_rate_calculator = std::make_unique<GTPReservoir>(nucleation_rate);
    } else {
        auto nucleation_rate_calculator = std::make_unique<ConstantRateCalculator>(nucleation_rate);
    }
    std::unique_ptr<Nucleation> nucleation = std::make_unique<Nucleation>(std::move(nucleation_rate_calculator));
    this->add_reaction(std::move(nucleation));

    // add denucleation
    std::unique_ptr<DenucleationRate> denucleation_rate_calculator = std::make_unique<DenucleationRate>(denucleation_rate);
    std::unique_ptr<Denucleation> denucleation = std::make_unique<Denucleation>(std::move(denucleation_rate_calculator));
    this->add_reaction(std::move(denucleation));

    // add hydrolysis
    std::unique_ptr<HydrolysisRate> hydrolysis_rate_calculator = std::make_unique<HydrolysisRate>(hydrolysis_rate);
    std::unique_ptr<Hydrolysis> hydrolysis = std::make_unique<Hydrolysis>(std::move(hydrolysis_rate_calculator));
    this->add_reaction(std::move(hydrolysis));

    // add addition
    std::unique_ptr<BaseRateCalulator> addition_rate_calculator;
    if (monomer_reservoir && gtp_reservoir) {
        auto addition_rate_calculator = std::make_unique<MonomerGTPReservoirUncapped>(addition_rate);
    } else if (monomer_reservoir) {
        auto addition_rate_calculator = std::make_unique<MonomerReservoirUncapped>(addition_rate);
    } else if (gtp_reservoir) {
        auto addition_rate_calculator = std::make_unique<GTPReservoirUncapped>(addition_rate);
    } else {
        auto addition_rate_calculator = std::make_unique<UncappedEndRate>(addition_rate);
    }
    std::unique_ptr<EndGrowth> addition = std::make_unique<EndGrowth>(std::move(addition_rate_calculator));
    this->add_reaction(std::move(addition));

    // add dissociation like in single_filament
    std::unique_ptr<HydrolisedStartRate> hydrolised_start_rate = std::make_unique<HydrolisedStartRate>(dissociation_rate);
    std::unique_ptr<StartShrinkage> start_shrinkage;
    if (gtp_reservoir) {
        // needs to removed gdp to pool for recovery
        auto start_shrinkage = std::make_unique<GTPReservoirStartShrinkage>(std::move(hydrolised_start_rate));
    } else {
        auto start_shrinkage = std::make_unique<StartShrinkage>(std::move(hydrolised_start_rate));
    }
    this->add_reaction(std::move(start_shrinkage));

    // add capping if required
    std::unique_ptr<BaseRateCalulator> capping_rate_calculator;
    if (capping_rate) {
        if (capper_reservoir && gtp_reservoir) {
            auto capping_rate_calculator = std::make_unique<CapperGTPReservoirUncapped>(capping_rate);
        } else if (monomer_reservoir) {
            auto capping_rate_calculator = std::make_unique<CapperReservoirUncapped>(capping_rate);
        } else if (gtp_reservoir) {
            auto capping_rate_calculator = std::make_unique<GTPReservoirUncapped>(capping_rate);
        } else {
            auto capping_rate_calculator = std::make_unique<UncappedEndRate>(capping_rate);
        }
    }
    std::unique_ptr<EndCapping> capping = std::make_unique<EndCapping>(std::move(capping_rate_calculator));
    this->add_reaction(std::move(capping));

    if (gtp_reservoir) {
        std::unique_ptr<GTPRecoveryRate> gtp_recovery_rate_calculator = std::make_unique<GTPRecoveryRate>(state->gtp_recovery_rate);
        std::unique_ptr<RecoverGTP> gtp_recovery = std::make_unique<RecoverGTP>(std::move(gtp_recovery_rate_calculator));
        this->add_reaction(std::move(gtp_recovery));
    }
}

MultiFilament::~MultiFilament() {
};