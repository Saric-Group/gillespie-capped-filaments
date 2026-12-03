# include "multi_filament.h"

MultiFilament::MultiFilament(
    double hydrolysis_rate, double dissociation_rate, 
    double addition_rate, double capping_rate, 
    double nucleation_rate, double denucleation_rate,
    unsigned int monomer_reservoir, unsigned int capper_reservoir,
    double poly_mono_fraction, double sequestration_rate, double splitting_rate,
    unsigned int gtp_reservoir, double gtp_recovery_rate,
    bool second_order_start_growth,
    bool monomer_lifetimes, std::string lifetime_filename
) : GillespieSolver() {
    if (monomer_lifetimes) {
        this->gillespie_state = new TimedGillespieState(
            monomer_reservoir, capper_reservoir,
            gtp_reservoir, lifetime_filename
        );
    } else {
        this->gillespie_state = new GillespieState(monomer_reservoir, capper_reservoir, gtp_reservoir);
    }

    this->populate_reactions(
        hydrolysis_rate, dissociation_rate, 
        addition_rate, capping_rate, 
        nucleation_rate, denucleation_rate,
        monomer_reservoir, capper_reservoir,
        poly_mono_fraction, sequestration_rate, splitting_rate,
        gtp_reservoir, gtp_recovery_rate,
        second_order_start_growth, monomer_lifetimes, lifetime_filename
    );
}

void MultiFilament::populate_reactions(
    double hydrolysis_rate, double dissociation_rate, 
    double addition_rate, double capping_rate, 
    double nucleation_rate, double denucleation_rate,
    unsigned int monomer_reservoir, unsigned int capper_reservoir,
    double poly_mono_fraction, double sequestration_rate, double splitting_rate,
    unsigned int gtp_reservoir, double gtp_recovery_rate,
    bool second_order_start_growth, bool monomer_lifetimes, std::string lifetime_filename
) {
    if (nucleation_rate <= 0.0) {nucleation_rate = addition_rate;};
    if (denucleation_rate <= 0.0) {denucleation_rate = dissociation_rate;};
    if (gtp_recovery_rate <= 0.0) {gtp_recovery_rate = hydrolysis_rate;};

    // nucleation
    std::unique_ptr<BaseRateCalulator> nucleation_rate_calculator;
    if (monomer_reservoir && gtp_reservoir) {
        nucleation_rate_calculator = std::make_unique<MonomerGTPReservoir>(nucleation_rate);
    } else if (monomer_reservoir) {
        if (poly_mono_fraction != 0.0) {
            nucleation_rate_calculator = std::make_unique<MonomerReservoirSecondOrder>(nucleation_rate, poly_mono_fraction);
        } else {
            nucleation_rate_calculator = std::make_unique<MonomerReservoir>(nucleation_rate);
        }
    } else if (gtp_reservoir) {
        nucleation_rate_calculator = std::make_unique<GTPReservoir>(nucleation_rate);
    } else {
        nucleation_rate_calculator = std::make_unique<ConstantRateCalculator>(nucleation_rate);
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
        addition_rate_calculator = std::make_unique<MonomerGTPReservoirUncapped>(addition_rate);
    } else if (monomer_reservoir) {
        addition_rate_calculator = std::make_unique<MonomerReservoirUncapped>(addition_rate);
    } else if (gtp_reservoir) {
        addition_rate_calculator = std::make_unique<GTPReservoirUncapped>(addition_rate);
    } else {
        addition_rate_calculator = std::make_unique<UncappedEndRate>(addition_rate);
    }
    std::unique_ptr<EndGrowth> addition = std::make_unique<EndGrowth>(std::move(addition_rate_calculator));
    this->add_reaction(std::move(addition));

    // add dissociation like in single_filament
    std::unique_ptr<HydrolisedStartRate> hydrolised_start_rate = std::make_unique<HydrolisedStartRate>(dissociation_rate);
    if (gtp_reservoir) {
        // needs to removed gdp to pool for recovery
        std::unique_ptr<StartShrinkage> start_shrinkage = std::make_unique<GTPReservoirStartShrinkage>(std::move(hydrolised_start_rate));
        this->add_reaction(std::move(start_shrinkage));
    } else {
        std::unique_ptr<StartShrinkage> start_shrinkage = std::make_unique<StartShrinkage>(std::move(hydrolised_start_rate));
        this->add_reaction(std::move(start_shrinkage));
    }

    if (second_order_start_growth) {
        std::unique_ptr<StartGrowthSecondOrder> start_growth_rate_calculator = std::make_unique<StartGrowthSecondOrder>(addition_rate, poly_mono_fraction);
        std::unique_ptr<StartGrowth> start_growth = std::make_unique<StartGrowth>(std::move(start_growth_rate_calculator));
        this->add_reaction(std::move(start_growth));
    }
    
    // add capping if required
    std::unique_ptr<BaseRateCalulator> capping_rate_calculator;
    if (capping_rate) {
        if (capper_reservoir && gtp_reservoir) {
            capping_rate_calculator = std::make_unique<CapperGTPReservoirUncapped>(capping_rate);
        } else if (capper_reservoir) {
            capping_rate_calculator = std::make_unique<CapperReservoirUncapped>(capping_rate);
        } else if (gtp_reservoir) {
            capping_rate_calculator = std::make_unique<GTPReservoirUncapped>(capping_rate);
        } else {
            capping_rate_calculator = std::make_unique<UncappedEndRate>(capping_rate);
        }
        std::unique_ptr<EndCapping> capping = std::make_unique<EndCapping>(std::move(capping_rate_calculator));
        this->add_reaction(std::move(capping));
    }

    if (sequestration_rate) {
        std::unique_ptr<CapperMonomerReservoirSecondOrder> sequestration_rate_calculator = std::make_unique<CapperMonomerReservoirSecondOrder>(sequestration_rate, poly_mono_fraction);
        std::unique_ptr<Sequestration> sequestration = std::make_unique<Sequestration>(std::move(sequestration_rate_calculator));
        this->add_reaction(std::move(sequestration));
    }

    if (splitting_rate) {
        std::unique_ptr<SplittingRate> splitting_rate_calculator = std::make_unique<SplittingRate>(splitting_rate);
        std::unique_ptr<Splitting> splitting = std::make_unique<Splitting>(std::move(splitting_rate_calculator));
        this->add_reaction(std::move(splitting));
    }

    if (gtp_reservoir) {
        std::unique_ptr<GTPRecoveryRate> gtp_recovery_rate_calculator = std::make_unique<GTPRecoveryRate>(gtp_recovery_rate);
        std::unique_ptr<RecoverGTP> gtp_recovery = std::make_unique<RecoverGTP>(std::move(gtp_recovery_rate_calculator));
        this->add_reaction(std::move(gtp_recovery));
    }
}

MultiFilament::~MultiFilament() {
};