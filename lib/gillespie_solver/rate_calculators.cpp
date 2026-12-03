# include "gillespie_states.h"
# include "rate_calculators.h"

BaseRateCalulator::BaseRateCalulator(double rate){
    this->rate = rate;
}

int ConstantRateCalculator::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate;
    return 1;
}

int MonomerDependentRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->n_gdp+gillespie_state->n_gtp+gillespie_state->n_cappers);
    return 1;
}

int PolymerDependentRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*gillespie_state->polymers.size();
    return 1;
}

int UncappedEndRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    return 1;
}

int CappedEndRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*gillespie_state->n_cappers;
    return 1;
}

int HydrolisedStartRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    this->n_gdp_start = 0;

    // find available sites
    for (unsigned int i=0;i<gillespie_state->polymers.size();i++) {
        if (
            (gillespie_state->polymers[i].size() > 2) &&
            (gillespie_state->polymers[i].monomers.front() == 1)
        ) {
            this->n_gdp_start++;
        }
    }
    
    *out_rate = this->n_gdp_start*this->rate;
    return 1;
}

int HydrolysisRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*gillespie_state->n_gtp;
    return 1;
}

int SplittingRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    // number of sites given as all connections between monomers, therefore number of monomers minus number of polymers
    *out_rate = this->rate*((gillespie_state->n_gtp+gillespie_state->n_gdp+gillespie_state->n_cappers)-gillespie_state->polymers.size());
    return 1;
}

// methods for reservoir classes
int BaseReservoirCalculator::multiply_gtp_reservoir_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate *= (double)(gillespie_state->gtp_reservoir-(gillespie_state->n_gtp+gillespie_state->dehydrolysed_gtp+gillespie_state->n_cappers))/(double)gillespie_state->gtp_reservoir;
    return 1;
}

int BaseReservoirCalculator::multiply_monomer_reservoir_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate *= (double)(gillespie_state->monomer_reservoir-(gillespie_state->n_gdp+gillespie_state->n_gtp))/(double)gillespie_state->monomer_reservoir;
    return 1;
}

int BaseReservoirCalculator::multiply_capper_reservoir_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate *= (double)(gillespie_state->capper_reservoir-gillespie_state->n_cappers)/(double)gillespie_state->capper_reservoir;
    return 1;
}

int GTPReservoir::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate;
    this->multiply_gtp_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int MonomerReservoir::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    if (gillespie_state->monomer_reservoir - (gillespie_state->n_gdp + gillespie_state->n_gtp) == 1) {
        // special case in second order nucleation, where nucleating here would cause an underflow in the monomer reservoir, so we set the rate to zero instead of a negative number
        *out_rate = 0.0;
        return 1;
    }
    *out_rate = this->rate;
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int CapperReservoir::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate;
    this->multiply_capper_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int MonomerGTPReservoir::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate;
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    this->multiply_gtp_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int CapperGTPReservoir::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate;
    this->multiply_capper_reservoir_rate(gillespie_state, out_rate);
    this->multiply_gtp_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int MonomerReservoirSecondOrder::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    if (gillespie_state->monomer_reservoir - (gillespie_state->n_gdp + gillespie_state->n_gtp) == 1) {
        // special case in second order nucleation, where nucleating here would cause an underflow in the monomer reservoir, so we set the rate to zero instead of a negative number
        *out_rate = 0.0;
        return 1;
    }
    *out_rate = this->rate * (double)(gillespie_state->monomer_reservoir - (gillespie_state->n_gdp + gillespie_state->n_gtp)) * this->poly_mono_fraction_rec;
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int StartGrowthSecondOrder::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate * (double)(gillespie_state->monomer_reservoir - (gillespie_state->n_gdp + gillespie_state->n_gtp)) * this->poly_mono_fraction_rec;
    *out_rate *= (double)(gillespie_state->polymers.size())/(double)gillespie_state->monomer_reservoir;
    return 1;
}

int CapperMonomerReservoirSecondOrder::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    // *out_rate = this->rate * (double)(gillespie_state->monomer_reservoir - (gillespie_state->n_gdp + gillespie_state->n_gtp)) * this->poly_mono_fraction_rec;
    // this->multiply_capper_reservoir_rate(gillespie_state, out_rate);
    *out_rate = this->rate * (double)(gillespie_state->capper_reservoir - (gillespie_state->n_cappers)) * this->poly_mono_fraction_rec;
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int MonomerGTPReservoirUncapped::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    this->multiply_gtp_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int CapperGTPReservoirUncapped::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    this->multiply_capper_reservoir_rate(gillespie_state, out_rate);
    this->multiply_gtp_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int MonomerReservoirUncapped::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    this->multiply_monomer_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int CapperReservoirUncapped::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    this->multiply_capper_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int GTPReservoirUncapped::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    this->multiply_gtp_reservoir_rate(gillespie_state, out_rate);
    return 1;
}

int DenucleationRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    this->lentwo_polymer_counter = 0;

    // find all possible sites for denucleation
    for (unsigned int i=0;i<gillespie_state->polymers.size();i++) {
        if (
            gillespie_state->polymers[i].size() == 2 && // has to be length two
            gillespie_state->polymers[i].monomers.front() != 0
        ) {
            this->lentwo_polymer_counter++;
        }
    }
    *out_rate = this->rate*this->lentwo_polymer_counter;
    return 1;
}

int GTPRecoveryRate::calculate_rate(BaseVState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*gillespie_state->dehydrolysed_gtp;
    return 1;
}