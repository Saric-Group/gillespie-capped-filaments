# include "reactions.h"

BaseReaction::BaseReaction(std::unique_ptr<BaseRateCalulator> rate_calculator)
{
    this->rate_calculator = std::move(rate_calculator);
}

// TODO: this would all be faster if they had pointers to the polymers

int Hydrolysis::react(std::unique_ptr<GillespieState>& gillespie_state, float *randnum)
{   
    this->gtp_counter=0;
    this->p_index=0;
    this->m_index=0;
    *randnum *= gillespie_state->n_gtp;
    while (this->gtp_counter<gillespie_state->n_gtp) {
        // TODO: this is where some time could be saved by skipping some elements
        // but this needs the right data structures for polymers
        if (gillespie_state->polymers[this->p_index][this->m_index] == 0) {
            this->gtp_counter++;
            if (*randnum < gtp_counter) {
                gillespie_state->polymers[p_index].monomers[m_index] = 1;
                gillespie_state->n_gtp--;
                gillespie_state->n_gdp++;
                gillespie_state->polymers[p_index].n_gtp--;
                gillespie_state->polymers[p_index].n_gdp++;
                return 1;
            }
        }

        this->m_index++;
        if (this->m_index == gillespie_state->polymers[this->p_index].size()) {
            this->m_index = 0;
            this->p_index++;
        }
    }
    std::printf("Hydrolysis failed\n");
    return 0;
}

int EndCapping::react(std::unique_ptr<GillespieState>& gillespie_state, float* randnum) {
    // all possible capping sites
    *randnum *= gillespie_state->polymers.size() - gillespie_state->n_cappers;

    this->p_index = 0;
    this->uncapped_counter = 0;

    while (this->p_index < gillespie_state->polymers.size()) {
        if (gillespie_state->polymers[this->p_index].monomers.back() != 2) {
            this->uncapped_counter++;
            if (*randnum < this->uncapped_counter) {
                gillespie_state->polymers[this->p_index].monomers.push_back(2);
                gillespie_state->n_cappers++;
                return 1;
            }
        }
        this->p_index++;
    }
    std::printf("EndCapping failed\n");
    return 0;
}

int StartShrinkage::react(std::unique_ptr<GillespieState>& gillespie_state, float* randnum) {
    this->p_index = 0;
    this->gdp_start_counter = 0;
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

    // choose site with random number
    *randnum *= this->n_gdp_start;
    while (this->p_index < this->n_gdp_start) {
        if (
            (gillespie_state->polymers[p_index].size() > 1) && 
            (gillespie_state->polymers[p_index].monomers.front() == 1)
        ) { 
            this->gdp_start_counter++;
            if (*randnum < this->gdp_start_counter) {
                gillespie_state->polymers[p_index].monomers.erase(
                    gillespie_state->polymers[p_index].monomers.begin()
                );
                gillespie_state->n_gdp--;
                gillespie_state->polymers[p_index].n_gdp--;
                return 1;
            }
        }
        p_index++;
    }
    std::printf("StartShrinkage failed\n");
    return 0;
}

int EndGrowth::react(std::unique_ptr<GillespieState>& gillespie_state, float* randnum) {
    this->p_index = 0;
    this->uncapped_counter = 0;

    // number of available sites for growth
    *randnum *= gillespie_state->polymers.size() - gillespie_state->n_cappers;
    while (this->p_index < gillespie_state->polymers.size()) {
        if (gillespie_state->polymers[this->p_index].monomers.back() != 2) {
            this->uncapped_counter++;
            if (*randnum < this->uncapped_counter) {
                gillespie_state->polymers[this->p_index].monomers.push_back(0);
                gillespie_state->n_gtp++;
                gillespie_state->polymers[this->p_index].n_gtp++;
                return 1;
            }
        }
        this->p_index++;
    }
    return 0;
}

// multi-filament/reservoir reactions
int Nucleation::react(std::unique_ptr<ReservoirState>& gillespie_state, float* randnum) {
    gillespie_state->polymers.push_back(VPolymer());
    gillespie_state->polymers.back().monomers.push_back(0);
    gillespie_state->n_gtp++;
    gillespie_state->polymers.back().n_gtp++;
    return 1;
}

int Denucleation::react(std::unique_ptr<ReservoirState>& gillespie_state, float* randnum) {
    this->p_index = 0;
    this->lenone_polymer_counter = 0;

    // find all possible sites for denucleation
    for (this->p_index=0;this->p_index<gillespie_state->polymers.size();this->p_index++) {
        if (gillespie_state->polymers[this->p_index].size() == 1) {
            this->lenone_polymer_counter++;
        }
    }

    *randnum *= this->lenone_polymer_counter;
    this->p_index = 0;
    this->lenone_polymer_counter = 0;
    while (this->p_index < gillespie_state->polymers.size()) {
        if (
            gillespie_state->polymers[this->p_index].size() == 1 && // has to be length one
            gillespie_state->polymers[this->p_index].monomers.front() != 0 // denucleate hydrolysed and cappers
        ) {
            this->lenone_polymer_counter++;
            if (*randnum < this->lenone_polymer_counter) {
                if (gillespie_state->polymers[this->p_index].monomers.front() == 1) {
                    gillespie_state->n_gdp--;
                    gillespie_state->dehydrolysed_gtp++;
                } else {
                    gillespie_state->n_cappers--;
                    gillespie_state->dehydrolysed_gtp++;
                }
                gillespie_state->polymers.erase(gillespie_state->polymers.begin() + p_index);
                // TODO: which methods need to interact with the reservoir state?
                return 1;
            }
        }
        this->p_index++;
    }
    std::printf("Denucleation failed\n");
    return 0;
}

int RecoverGTP::react(std::unique_ptr<ReservoirState>& gillespie_state, float* randnum) {
    // TODO: maybe it makes sense to do n at a time here? If yes also add to rate.
    gillespie_state->dehydrolysed_gtp--;
    return 1;
}

int GTPReservoirStartShrinkage::react(std::unique_ptr<ReservoirState>& reservoir_state, float* randnum) {
    if (StartShrinkage::react(reinterpret_cast<std::unique_ptr<GillespieState>&>(reservoir_state), randnum)) {
        reservoir_state->dehydrolysed_gtp++;
        return 1;
    }
    return 0;
}
