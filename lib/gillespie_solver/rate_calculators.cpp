# include "gillespie_states.h"
# include "rate_calculators.h"

BaseRateCalulator::BaseRateCalulator(float rate){
    this->rate = rate;
}

int ConstantRateCalculator::calculate_rate(GillespieState* gillespie_state, float* out_rate) {
    *out_rate = this->rate;
    return 1;
}

int MonomerDependentRate::calculate_rate(GillespieState* gillespie_state, float* out_rate) {
    *out_rate = this->rate*(gillespie_state->n_gdp+gillespie_state->n_gtp+gillespie_state->n_cappers);
    return 1;
}

int PolymerDependentRate::calculate_rate(GillespieState* gillespie_state, float* out_rate) {
    *out_rate = this->rate*gillespie_state->polymers.size();
    return 1;
}

int UncappedEndRate::calculate_rate(GillespieState* gillespie_state, float* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
    return 1;
}

int CappedEndRate::calculate_rate(GillespieState* gillespie_state, float* out_rate) {
    *out_rate = this->rate*gillespie_state->n_cappers;
    return 1;
}

int HydrolisedStartRate::calculate_rate(GillespieState* gillespie_state, float* out_rate) {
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

int HydrolysisRate::calculate_rate(GillespieState* gillespie_state, float* out_rate) {
    *out_rate = this->rate*gillespie_state->n_gtp;
    return 1;
}