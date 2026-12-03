# include "reactions.h"

BaseReaction::BaseReaction(std::unique_ptr<BaseRateCalulator> rate_calculator)
{
    this->rate_calculator = std::move(rate_calculator);
}

// TODO: this would all be faster if they had pointers to the polymers

int Hydrolysis::react(BaseVState* gillespie_state, double *randnum)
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
                gillespie_state->hydrolyse(this->p_index, this->m_index);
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

int EndCapping::react(BaseVState* gillespie_state, double* randnum) {
    // all possible capping sites
    *randnum *= gillespie_state->polymers.size() - gillespie_state->n_cappers;

    this->p_index = 0;
    this->uncapped_counter = 0;

    while (this->p_index < gillespie_state->polymers.size()) {
        if (gillespie_state->polymers[this->p_index].monomers.back() != 2) {
            this->uncapped_counter++;
            if (*randnum < this->uncapped_counter) {
                gillespie_state->cap_end(this->p_index);
                return 1;
            }
        }
        this->p_index++;
    }
    std::printf("EndCapping failed\n");
    return 0;
}

int StartShrinkage::react(BaseVState* gillespie_state, double* randnum) {
    this->p_index = 0;
    this->gdp_start_counter = 0;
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

    // choose site with random number
    *randnum *= this->n_gdp_start;
    while (this->p_index < gillespie_state->polymers.size()) {
        if (
            (gillespie_state->polymers[this->p_index].size() > 2) && 
            (gillespie_state->polymers[this->p_index].monomers.front() == 1)
        ) { 
            this->gdp_start_counter++;
            if (*randnum < this->gdp_start_counter) {
                gillespie_state->shrink_start(this->p_index);
                return 1;
            }
        }
        p_index++;
    }
    std::printf("StartShrinkage failed\n");
    return 0;
}

int EndGrowth::react(BaseVState* gillespie_state, double* randnum) {
    this->p_index = 0;
    this->uncapped_counter = 0;

    // number of available sites for growth
    *randnum *= gillespie_state->polymers.size() - gillespie_state->n_cappers;
    while (this->p_index < gillespie_state->polymers.size()) {
        if (gillespie_state->polymers[this->p_index].monomers.back() != 2) {
            this->uncapped_counter++;
            if (*randnum < this->uncapped_counter) {
                gillespie_state->grow_end(this->p_index);
                return 1;
            }
        }
        this->p_index++;
    }
    return 0;
}

// multi-filament/reservoir reactions
int Nucleation::react(BaseVState* gillespie_state, double* randnum) {
    gillespie_state->nucleate();
    return 1;
}

int Denucleation::react(BaseVState* gillespie_state, double* randnum) {
    this->p_index = 0;
    this->lentwo_polymer_counter = 0;

    // find all possible sites for denucleation
    for (this->p_index=0;this->p_index<gillespie_state->polymers.size();this->p_index++) {
        if (
            gillespie_state->polymers[this->p_index].size() == 2 && // has to be length two
            gillespie_state->polymers[this->p_index].monomers.front() != 0
        ) { // denucleate hydrolysed and cappers) {
            this->lentwo_polymer_counter++;
        }
    }

    *randnum *= this->lentwo_polymer_counter;
    this->p_index = 0;
    this->lentwo_polymer_counter = 0;
    while (this->p_index < gillespie_state->polymers.size()) {
        if (
            gillespie_state->polymers[this->p_index].size() == 2 && // has to be length two
            gillespie_state->polymers[this->p_index].monomers.front() != 0 // denucleate hydrolysed and cappers
        ) {
            this->lentwo_polymer_counter++;
            if (*randnum < this->lentwo_polymer_counter) {
                gillespie_state->denucleate(this->p_index);
                // gillespie_state->dehydrolysed_gtp+=2;
                return 1;
            }
        }
        this->p_index++;
    }
    std::printf("Denucleation failed\n");
    return 0;
}

int Sequestration::react(BaseVState* gillespie_state, double* randnum) {
    gillespie_state->nucleate_capped(true); // mark as sequestration using true
    return 1;
}

int RecoverGTP::react(BaseVState* gillespie_state, double* randnum) {
    // TODO: maybe it makes sense to do n at a time here? If yes also add to rate.
    gillespie_state->dehydrolysed_gtp--;
    return 1;
}

int GTPReservoirStartShrinkage::react(BaseVState* gillespie_state, double* randnum) {
    if (StartShrinkage::react(gillespie_state, randnum)) {
        gillespie_state->dehydrolysed_gtp++;
        return 1;
    }
    return 0;
}

int Splitting::react(BaseVState* gillespie_state, double* randnum) {
    this->site_index = 0;
    this->m_index = 0;
    this->p_index = 0;
    // make a random number to chose splitting site
    // should split the polymer between monomer index and index+1
    // therefore remove one location for each polymer, that being the end where it cannot be split
    this->n_sites = (gillespie_state->n_gtp + gillespie_state->n_gdp + gillespie_state->n_cappers) - gillespie_state->polymers.size();
    *randnum *= this->n_sites;

    while (this->site_index < this->n_sites) {
        if (*randnum < this->site_index + 1) {
            // check if site is valid, therefore not at the end of the polymer
            // TODO: can be removed once function is sure to work
            if (this->m_index == gillespie_state->polymers[this->p_index].size() - 1) {
                std::printf("Splitting at invalid site: polymer %u, monomer %u\n", this->p_index, this->m_index);
                std::printf("Done for %u sites and site index %u\n", this->n_sites, this->site_index);
                return 0;
            }

            // perform splitting
            gillespie_state->split(this->p_index, this->m_index);
            return 1;
        }

        this->site_index++;
        this->m_index++;
        if (this->m_index == gillespie_state->polymers[this->p_index].size() - 1) {
            // end of polymer, move to next and do not increment site index
            this->m_index = 0;
            this->p_index++;
        }
    }

    std::printf("Splitting failed\n");
    return 0;
}

int StartGrowth::react(BaseVState* gillespie_state, double* randnum) {
    // this->p_index = 0;

    // number of available sites for growth
    *randnum *= (double)(gillespie_state->polymers.size());
    gillespie_state->grow_start((unsigned int)*randnum);
    return 1;

    // this is only here for historical reasons:
    std::printf("StartGrowth failed\n");
    return 0;
}