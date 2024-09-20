# include "gillespie_states.h"
# include "rate_calculators.h"

BaseRateCalulator::BaseRateCalulator(double rate){
    this->rate = rate;
}

int ConstantRateCalculator::calculate_rate(GillespieState* gillespie_state, double* out_rate) {
    *out_rate = this->rate;
    return 0;
}

int MonomerDependentRate::calculate_rate(GillespieState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->n_gdp+gillespie_state->n_gtp+gillespie_state->n_cappers);
    return 0;
}

int PolymerDependentRate::calculate_rate(GillespieState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*gillespie_state->polymers.size();
    return 0;
}

int UncappedEndRate::calculate_rate(GillespieState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*(gillespie_state->polymers.size()-gillespie_state->n_cappers);
}

int CappedEndRate::calculate_rate(GillespieState* gillespie_state, double* out_rate) {
    *out_rate = this->rate*gillespie_state->n_cappers;
}

int HydrolisedStartRate::calculate_rate(GillespieState* gillespie_state, double* out_rate) {
    this->n_gdp_start = 0;

    // find available sites
    for (int i=0;i<gillespie_state->polymers.size();i++) {
        if (
            (gillespie_state->polymers[p_index].size() > 1) &&
            (gillespie_state->polymers[i].monomers.front() == 1)
        ) {
            this->n_gdp_start++;
        }
    }
    
    *out_rate = this->n_gdp_start*this->rate;
}