# include "gillespie_states.h"
# include "rate_calculators.h"

BaseRateCalulator::BaseRateCalulator(float rate){
    this->rate = rate;
}

int ConstantRateCalculator::calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float* out_rate) {
    *out_rate = this->rate;
    return 1;
}

int MonomerDependentRate::calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float* out_rate) {
    *out_rate = this->rate*(gillespie_state->n_gdp+gillespie_state->n_gtp+gillespie_state->n_cappers);
    return 1;
}

int PolymerDependentRate::calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float* out_rate) {
    *out_rate = this->rate*gillespie_state->polymers.size();
    return 1;
}

int UncappedEndRate::calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    return 1;
}

int CappedEndRate::calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float* out_rate) {
    *out_rate = this->rate*gillespie_state->n_cappers;
    return 1;
}

int HydrolisedStartRate::calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float* out_rate) {
    this->n_gdp_start = 0;

    // find available sites
    for (unsigned int i=0;i<gillespie_state->polymers.size();i++) {
        if (
            (gillespie_state->polymers[p_index].size() > 1) &&
            (gillespie_state->polymers[i].monomers.front() == 1)
        ) {
            this->n_gdp_start++;
        }
    }
    
    *out_rate = this->n_gdp_start*this->rate;
    return 1;
}

int HydrolysisRate::calculate_rate(std::unique_ptr<GillespieState>& gillespie_state, float* out_rate) {
    *out_rate = this->rate*gillespie_state->n_gtp;
    return 1;
}

// methods for reservoir classes
int BaseReservoirCalculator::multiply_gtp_reservoir_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    *out_rate = (float)(reservoir_state->gtp_reservoir-(reservoir_state->n_gtp+reservoir_state->dehydrolysed_gtp))/(float)reservoir_state->gtp_reservoir;
    return 1;
}

int BaseReservoirCalculator::multiply_monomer_reservoir_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    *out_rate = (float)(reservoir_state->monomer_reservoir-(reservoir_state->n_gdp+reservoir_state->n_gtp))/(float)reservoir_state->monomer_reservoir;
    return 1;
}

int BaseReservoirCalculator::multiply_capper_reservoir_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    *out_rate = (float)(reservoir_state->capper_reservoir-reservoir_state->n_cappers)/(float)reservoir_state->capper_reservoir;
    return 1;
}

int GTPReservoir::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_gtp_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate;
    return 1;
}

int MonomerReservoir::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_monomer_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate;
    return 1;
}

int CapperReservoir::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_capper_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate;
    return 1;
}

int MonomerGTPReservoir::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_monomer_reservoir_rate(reservoir_state, out_rate);
    this->multiply_gtp_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate;
    return 1;
}

int CapperGTPReservoir::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_capper_reservoir_rate(reservoir_state, out_rate);
    this->multiply_gtp_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate;
    return 1;
}

int MonomerGTPReservoirUncapped::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_monomer_reservoir_rate(reservoir_state, out_rate);
    this->multiply_gtp_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate*(reservoir_state->monomer_reservoir-reservoir_state->n_cappers);
    return 1;
}

int CapperGTPReservoirUncapped::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_capper_reservoir_rate(reservoir_state, out_rate);
    this->multiply_gtp_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate*(reservoir_state->capper_reservoir-reservoir_state->n_cappers);
    return 1;
}

int MonomerReservoirUncapped::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_monomer_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate*(reservoir_state->monomer_reservoir-reservoir_state->n_cappers);
    return 1;
}

int CapperReservoirUncapped::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_capper_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate*(reservoir_state->capper_reservoir-reservoir_state->n_cappers);
    return 1;
}

int GTPReservoirUncapped::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->multiply_gtp_reservoir_rate(reservoir_state, out_rate);
    *out_rate *= this->rate*(reservoir_state->gtp_reservoir-reservoir_state->n_cappers);
    return 1;
}

int DenucleationRate::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    this->lenone_polymer_counter = 0;

    // find all possible sites for denucleation
    for (unsigned int i=0;i<reservoir_state->polymers.size();i++) {
        if (reservoir_state->polymers[i].size() == 1) {
            this->lenone_polymer_counter++;
        }
    }
    *out_rate *= this->rate*this->lenone_polymer_counter;
    return 1;
}

int GTPRecoveryRate::calculate_rate(std::unique_ptr<ReservoirState>& reservoir_state, float* out_rate) {
    *out_rate = this->rate*reservoir_state->dehydrolysed_gtp;
    return 1;
}