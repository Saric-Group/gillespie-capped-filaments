# pragma once

# include <vector>
# include <set>
# include <fstream>

struct VPolymer
{   
public:
    // TODO: could be interesting to instead collect the state vector as sets or something
    unsigned int n_gtp {0};
    unsigned int n_gdp {0};
    bool is_sequestrated {false};
    std::vector<int> monomers;
    VPolymer(/* args */){};
    ~VPolymer(){};
    unsigned int size(){return this->monomers.size();};
    int operator[](int index){return this->monomers[index];};

};

class BaseVState
{
public:
    unsigned int n_gtp {0}; // TODO: maybe also save n_denucleable (len 1)
    unsigned int n_gdp {0};
    unsigned int n_cappers {0};
    unsigned int n_sequestrated {0};

    unsigned int monomer_reservoir{0};
    unsigned int capper_reservoir{0};
    unsigned int gtp_reservoir{0};
    unsigned int dehydrolysed_gtp {0}; // TODO: is this necessary?

    long double time {0};
    std::vector<VPolymer> polymers;

    virtual ~BaseVState() = default;
    virtual void finish(){};

    virtual void grow_end(unsigned int p_index) = 0;
    virtual void grow_start(unsigned int p_index) = 0;
    virtual void shrink_start(unsigned int p_index) = 0;
    virtual void shrink_end(unsigned int p_index) = 0;
    virtual void cap_end(unsigned int p_index) = 0;
    virtual void hydrolyse(unsigned int p_index, unsigned int m_index) = 0;
    virtual void nucleate() = 0;
    virtual void denucleate(unsigned int p_index) = 0;
    virtual void nucleate_capped(bool is_sequestration=false) = 0;
    virtual void split(unsigned int p_index, unsigned int m_index) = 0;
};

class GillespieState : public BaseVState
{
public:
    GillespieState(unsigned int monomer_reservoir=0, unsigned int capper_reservoir=0, unsigned int gtp_reservoir=0)
    {
        this->monomer_reservoir = monomer_reservoir;
        this->capper_reservoir = capper_reservoir;
        this->gtp_reservoir = gtp_reservoir;
    };

    void grow_end(unsigned int p_index) override {
        this->polymers[p_index].monomers.push_back(0);
        this->n_gtp++;
        this->polymers[p_index].n_gtp++;
    }

    void grow_start(unsigned int p_index) override {
        this->polymers[p_index].monomers.insert(this->polymers[p_index].monomers.begin(), 0);
        this->n_gtp++;
        this->polymers[p_index].n_gtp++;
    }

    void shrink_start(unsigned int p_index) override {
        int m_type = this->polymers[p_index].monomers.front();
        
        if (m_type == 0) {
            this->n_gtp--;
            this->polymers[p_index].n_gtp--;
        } else if (m_type == 1) {
            this->n_gdp--;
            this->polymers[p_index].n_gdp--;
        } else if (m_type == 2) {
            this->n_cappers--;
        } else {
            printf("Error, unknown monomer type in shrink_start\n");
            printf("Should only find 0, 1 or 2 but found %d\n", m_type);
            return;
        }

        this->polymers[p_index].monomers.erase(
            this->polymers[p_index].monomers.begin()
        );
    }

    void shrink_end(unsigned int p_index) override {
        int m_type = this->polymers[p_index].monomers.back();
        if (m_type == 0) {
            this->n_gtp--;
            this->polymers[p_index].n_gtp--;
        } else if (m_type == 1) {
            this->n_gdp--;
            this->polymers[p_index].n_gdp--;
        } else if (m_type == 2) {
            this->n_cappers--;
        } else {
            printf("Error, unknown monomer type in shrink_end\n");
            printf("Should only find 0, 1 or 2 but found %d\n", m_type);
            return;
        }
        this->polymers[p_index].monomers.pop_back();
    }

    void cap_end(unsigned int p_index) override {
        this->polymers[p_index].monomers.push_back(2);
        this->n_cappers++;
    }

    void hydrolyse(unsigned int p_index, unsigned int m_index) override {
        this->polymers[p_index].monomers[m_index] = 1;
        this->n_gtp--;
        this->n_gdp++;
        this->polymers[p_index].n_gtp--;
        this->polymers[p_index].n_gdp++;
    }

    void nucleate() override {
        this->polymers.push_back(VPolymer());
        this->polymers.back().monomers.push_back(0);
        this->polymers.back().monomers.push_back(0);
        this->n_gtp += 2;
        this->polymers.back().n_gtp += 2;
    }

    void denucleate(unsigned int p_index) override {
        // TODO: make denucleation a process for dimers
        for (unsigned int i = 0; i < this->polymers[p_index].monomers.size(); i++) {
            int m_type = this->polymers[p_index].monomers[i];
            if (m_type == 0) {
                this->n_gtp--;
            } else if (m_type == 1) {
                this->n_gdp--;
            } else if (m_type == 2) {
                this->n_cappers--;
            } else {
                printf("Error, unknown monomer type in denucleate\n");
                printf("Should only find 0, 1 or 2 but found %d\n", m_type);
                return;
            };
        }
        if (this->polymers[p_index].is_sequestrated) {
            this->n_sequestrated--;
        }

        this->polymers[p_index].monomers.clear();
        this->polymers.erase(this->polymers.begin() + p_index);
    }

    void nucleate_capped(bool is_sequestration=false) override {
        this->polymers.push_back(VPolymer());
        this->polymers.back().monomers.push_back(0);
        this->polymers.back().monomers.push_back(2);
        this->n_cappers++;
        this->n_gtp += 1;
        this->polymers.back().n_gtp += 1;
        this->n_sequestrated += is_sequestration ? 1 : 0;
        this->polymers.back().is_sequestrated = is_sequestration;
    }
    
    void split(unsigned int p_index, unsigned int m_index) override {
        // cannot split at last monomer of polymers
        // "Error" out if attempted
        if (m_index == this->polymers[p_index].size() - 1) {
            // cannot split at ends
            std::printf("Error: attempted split at end of polymer\n");
            std::printf("Did not perform split`\n");
            return;
        }

        // denucleation for size 2
        if (this->polymers[p_index].size() == 2) {
            this->denucleate(p_index);
            return;
        }
        
        if (m_index == 0) {
            // splitting at start is just shrinkage
            this->shrink_start(p_index);
            return;
        }

        if (m_index == this->polymers[p_index].size() - 2) {
            // splitting at the end is end shrinkage
            this->shrink_end(p_index);
            return;
        }

        // now all special cases are handled, actually split at site
        this->polymers.push_back(VPolymer());
        VPolymer& new_polymer = this->polymers.back();
        VPolymer& old_polymer = this->polymers[p_index];
        for (unsigned int i = m_index + 1; i < old_polymer.monomers.size(); i++) {
            int m_type = old_polymer.monomers[i];
            new_polymer.monomers.push_back(m_type);
            if (m_type == 0) {
                new_polymer.n_gtp++;
                old_polymer.n_gtp--;
            } else if (m_type == 1) {
                new_polymer.n_gdp++;
                old_polymer.n_gdp--;
            } else if (m_type == 2) {
                continue;
            } else {
                printf("Error, unknown monomer type in splitting\n");
                printf("Should only find 0, 1 or 2 but found %d\n", m_type);
                return;
            }
        }
        old_polymer.monomers.erase(
            old_polymer.monomers.begin() + m_index + 1,
            old_polymer.monomers.end()
        );
    }
};

class TimedGillespieState : public GillespieState
{
public:
    float last_lifetime {0};
    std::vector<std::vector<float>> lifetimes;
    std::ofstream lifetime_file;

    TimedGillespieState(std::string lifetime_filename) : GillespieState()
    {
        this->lifetime_file = std::ofstream(lifetime_filename, std::ios::binary);
    };

    TimedGillespieState(
        unsigned int monomer_reservoir=0, 
        unsigned int capper_reservoir=0, 
        unsigned int gtp_reservoir=0,
        std::string lifetime_filename="gillespie_monomer_lifetimes.bin"
    ) : GillespieState(monomer_reservoir, capper_reservoir, gtp_reservoir)
    {
        this->lifetime_file = std::ofstream(lifetime_filename, std::ios::binary);
    };

    void finish() override {
        this->lifetime_file.flush();
        this->lifetime_file.close();
    };

    void grow_end(unsigned int p_index) override {
        GillespieState::grow_end(p_index);
        this->lifetimes[p_index].push_back(this->time);
    }

    void grow_start(unsigned int p_index) override {
        GillespieState::grow_start(p_index);
        this->lifetimes[p_index].insert(this->lifetimes[p_index].begin(), this->time);
    }

    void shrink_start(unsigned int p_index) override {
        // TODO: for clarity sake this could be a bytestream that the printer writes to file?
        this->last_lifetime = this->time - this->lifetimes[p_index].front();
        if (this->polymers[p_index].monomers.front() != 2 && !(this->polymers[p_index].is_sequestrated)) {
            this->lifetime_file.write(
                reinterpret_cast<char*>(&this->last_lifetime),
                sizeof this->last_lifetime
            );
        }
        
        this->lifetimes[p_index].erase(this->lifetimes[p_index].begin());
        GillespieState::shrink_start(p_index);
    }

    void shrink_end(unsigned int p_index) override {
        this->last_lifetime = this->time - this->lifetimes[p_index].back();

        if (this->polymers[p_index].monomers.back() != 2 && !(this->polymers[p_index].is_sequestrated)) {
            this->lifetime_file.write(
                reinterpret_cast<char*>(&this->last_lifetime),
                sizeof this->last_lifetime
            );
        }

        this->lifetimes[p_index].pop_back();
        GillespieState::shrink_end(p_index);
    }

    void cap_end(unsigned int p_index) override {
        GillespieState::cap_end(p_index);
        this->lifetimes[p_index].push_back(this->time);
    }

    void nucleate() override {
        GillespieState::nucleate();
        this->lifetimes.push_back(std::vector<float>());
        this->lifetimes.back().push_back(this->time);
        this->lifetimes.back().push_back(this->time);
    }

    void denucleate(unsigned int p_index) override {
        // check all lifetimes for this polymer and write to file
        for (unsigned int i=0; i < this->lifetimes[p_index].size(); i++) {
            this->last_lifetime = this->time - this->lifetimes[p_index][i];

            if (this->polymers[p_index].monomers[i] != 2 && !(this->polymers[p_index].is_sequestrated)) {
                // only print non-capper lifetimes
                this->lifetime_file.write(
                    reinterpret_cast<char*>(&this->last_lifetime),
                    sizeof this->last_lifetime
                );
            }
        }
        
        this->lifetimes[p_index].clear();
        this->lifetimes.erase(this->lifetimes.begin() + p_index);
        GillespieState::denucleate(p_index);
    }

    void nucleate_capped(bool is_sequestration=false) override {
        GillespieState::nucleate_capped(is_sequestration);
        this->lifetimes.push_back(std::vector<float>());
        this->lifetimes.back().push_back(this->time);
        this->lifetimes.back().push_back(this->time);
    }

    void split(unsigned int p_index, unsigned int m_index) override {
        bool skip_lifetime_handling = false;
        // first make sure we even need to handle lifetimes, special cases are handled from within split()
        if (
            (m_index == this->polymers[p_index].size() - 1) || // impossible split location
            (m_index == 0) || // splitting at start is just shrinkage
            (m_index == this->polymers[p_index].size() - 2) || // splitting at end is just shrinkage
            (this->polymers[p_index].size() == 2) // denucleation for size 2
        ) {
            skip_lifetime_handling = true;
        }

        GillespieState::split(p_index, m_index);
        if (skip_lifetime_handling) {
            return;
        }

        // new polymer created, need to move lifetimes
        this->lifetimes.push_back(std::vector<float>());
        for (unsigned int i = m_index + 1; i < this->lifetimes[p_index].size(); i++) {
            this->lifetimes.back().push_back(this->lifetimes[p_index][i]);
        }
        this->lifetimes[p_index].erase(
            this->lifetimes[p_index].begin() + m_index + 1,
            this->lifetimes[p_index].end()
        );
    }
};

class FRAPGillespieState : public TimedGillespieState
{   
    public:
        unsigned int fluorescent_monomers {0};
        std::vector<std::vector<uint8_t>> is_fluorescent;
        std::ofstream frap_file, frap_times_file;

        std::vector<unsigned int> fluorescence_limits;
        std::vector<std::ofstream> fluorescence_limit_files;

        FRAPGillespieState(std::string lifetime_filename) : TimedGillespieState(lifetime_filename) {
            this->frap_file = std::ofstream("gillespie_frap.bin", std::ios::binary);
            this->frap_times_file = std::ofstream("gillespie_frap_times.bin", std::ios::binary);
        };
        
        FRAPGillespieState(
            unsigned int monomer_reservoir=0, 
            unsigned int capper_reservoir=0, 
            unsigned int gtp_reservoir=0,
            std::string lifetime_filename="gillespie_monomer_lifetimes.bin"
        ) : TimedGillespieState(monomer_reservoir, capper_reservoir, gtp_reservoir, lifetime_filename) {
            this->frap_file = std::ofstream("gillespie_frap.bin", std::ios::binary);
            this->frap_times_file = std::ofstream("gillespie_frap_times.bin", std::ios::binary);
        };

        void add_fluorescence_limit(unsigned int limit) {
            this->fluorescence_limits.push_back(limit);
            std::ofstream new_file(
                "gillespie_frap_limit" + std::to_string(limit) + ".bin",
                std::ios::binary
            );
            this->fluorescence_limit_files.push_back(std::move(new_file));
        };

        void finish() override {
            TimedGillespieState::finish();
            this->frap_file.flush();
            this->frap_file.close();
            this->frap_times_file.flush();
            this->frap_times_file.close();

            for (unsigned int i = 0; i < this->fluorescence_limit_files.size(); i++) {
                this->fluorescence_limit_files[i].flush();
                this->fluorescence_limit_files[i].close();
            }
        };

        void write_limit_fluorescence(unsigned int limit_index) {
            unsigned int limit = this->fluorescence_limits[limit_index];
            unsigned int count = 0;
            for (unsigned int j = 0; j < this->is_fluorescent.size(); j++) {
                if (this->polymers[j].size() >= limit) {
                    for (unsigned int k = 0; k < this->is_fluorescent[j].size(); k++) {
                        if (this->is_fluorescent[j][k]) {
                            count++;
                        }
                    }
                }
            }
            this->fluorescence_limit_files[limit_index].write(
                reinterpret_cast<char*>(&count),
                sizeof count
            );

            // std::printf("Wrote fluorescence limit %d count %d at time %Lf\n", limit, count, this->time);
        };

        void write_fluorescence() {
            this->frap_times_file.write(
                reinterpret_cast<char*>(&this->time),
                sizeof this->time
            );
            this->frap_file.write(
                reinterpret_cast<char*>(&this->fluorescent_monomers),
                sizeof this->fluorescent_monomers
            );

            for (unsigned int i = 0; i < this->fluorescence_limits.size(); i++) {
                this->write_limit_fluorescence(i);
            }
        };

        void grow_end(unsigned int p_index) override {
            TimedGillespieState::grow_end(p_index);
            this->is_fluorescent[p_index].push_back(1);
            this->fluorescent_monomers++;

            write_fluorescence();
        };

        void grow_start(unsigned int p_index) override {
            TimedGillespieState::grow_start(p_index);
            // differentiate between regular start growth (usually not included)
            // and the second order start growth of a sequestrated polymer (which should not add to fluorescence)
            if (!this->polymers[p_index].is_sequestrated) {
                this->is_fluorescent[p_index].insert(this->is_fluorescent[p_index].begin(), 1);
                this->fluorescent_monomers++;

                write_fluorescence();
            } else {
                this->is_fluorescent[p_index].insert(this->is_fluorescent[p_index].begin(), 0);
            }
        };

        void cap_end(unsigned int p_index) override {
            TimedGillespieState::cap_end(p_index);
            this->is_fluorescent[p_index].push_back(0);

            write_fluorescence();
        };

        void shrink_start(unsigned int p_index) override {
            TimedGillespieState::shrink_start(p_index);
            if (this->is_fluorescent[p_index].front()) {
                this->fluorescent_monomers--;

                write_fluorescence();
            }
            this->is_fluorescent[p_index].erase(
                this->is_fluorescent[p_index].begin()
            );

        };

        void shrink_end(unsigned int p_index) override {
            TimedGillespieState::shrink_end(p_index);
            if (this->is_fluorescent[p_index].back()) {
                this->fluorescent_monomers--;

                write_fluorescence();
            }
            this->is_fluorescent[p_index].pop_back();
        };

        void nucleate() override {
            TimedGillespieState::nucleate();
            this->is_fluorescent.push_back(std::vector<uint8_t>());
            this->is_fluorescent.back().push_back(1);
            this->is_fluorescent.back().push_back(1);
            this->fluorescent_monomers+=2;
            write_fluorescence();
        };

        void denucleate(unsigned int p_index) override {
            // capping monomers are not fluorescent, so check first if regular monomer type
            for (unsigned int i = 0; i < this->is_fluorescent[p_index].size(); i++) {
                if (this->is_fluorescent[p_index][i]) {
                    this->fluorescent_monomers--;
                }
            }
            write_fluorescence();

            TimedGillespieState::denucleate(p_index);
            this->is_fluorescent[p_index].clear();
            this->is_fluorescent.erase(this->is_fluorescent.begin() + p_index);
        };

        void nucleate_capped(bool is_sequestration=false) override {
            TimedGillespieState::nucleate_capped(is_sequestration);
            this->is_fluorescent.push_back(std::vector<uint8_t>());
            if (is_sequestration) {
                // if this is a sequestration nucleation, the monomer is not fluorescent
                this->is_fluorescent.back().push_back(0);
                this->is_fluorescent.back().push_back(0);
            } else {
                // otherwise only the tail monomer fluoresces
                this->is_fluorescent.back().push_back(1);
                this->is_fluorescent.back().push_back(0);
                this->fluorescent_monomers+=1;
                write_fluorescence();
            }
        };

        void split(unsigned int p_index, unsigned int m_index) override {
            bool skip_fluorescence_handling = false;
            // first make sure we even need to handle fluorescence, special cases are handled from witthin split()
            if (
                (m_index == this->polymers[p_index].size() - 1) || // impossible split location
                (m_index == 0) || // splitting at start is just shrinkage
                (m_index == this->polymers[p_index].size() - 2) || // splitting at end is just shrinkage
                (this->polymers[p_index].size() == 2) // denucleation for size 2
            ) {
                skip_fluorescence_handling = true;
            }

            TimedGillespieState::split(p_index, m_index);
            if (skip_fluorescence_handling) {
                return;
            }

            // new polymer created, need to move fluorescence info
            this->is_fluorescent.push_back(std::vector<uint8_t>());
            for (unsigned int i = m_index + 1; i < this->is_fluorescent[p_index].size(); i++) {
                uint8_t is_fluor = this->is_fluorescent[p_index][i];
                this->is_fluorescent.back().push_back(is_fluor);
            }
            this->is_fluorescent[p_index].erase(
                this->is_fluorescent[p_index].begin() + m_index + 1,
                this->is_fluorescent[p_index].end()
            );

            write_fluorescence();
        };
};