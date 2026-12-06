# pragma once
/// The simulated state: filaments as vectors of monomer types, global counters and reservoir sizes, and the
/// mutations that reactions apply. Header-only (gillespie_states.cpp is empty).
///
/// Three layers, each override calling its parent first:
/// - GillespieState: changes the filaments and keeps the counters.
/// - TimedGillespieState: also keeps the binding time of every monomer and writes a lifetime whenever a monomer
///   leaves a filament (gillespie_monomer_lifetimes.bin).
/// - FRAPGillespieState: also keeps a fluorescence flag per monomer and writes the FRAP files at every change of the
///   fluorescent count.
/// Per-monomer data of the upper layers lives in arrays parallel to `polymers`, which every mutation must keep in step.

# include <vector>
# include <set>
# include <fstream>

# include "output_format.h"

/// One filament. monomers[0] is the minus ("start") end, which shrinks; monomers.back() the plus ("end") end, which
/// grows. Monomer types: 0 GTP, 1 GDP, 2 capper; at most one capper, always at the plus end.
struct VPolymer
{   
public:
    unsigned int n_gtp {0};  ///< GTP monomers in this filament
    unsigned int n_gdp {0};  ///< GDP monomers in this filament
    bool is_sequestrated {false};  ///< a sequestered complex [GTP, capper], not a real filament
    std::vector<int> monomers;
    VPolymer(/* args */){};
    ~VPolymer(){};
    unsigned int size(){return this->monomers.size();};
    int operator[](int index){return this->monomers[index];};

};

/// State interface used by rate calculators, reactions and printers.
///
/// Free monomers are not stored: free = monomer_reservoir - (n_gtp + n_gdp); free regulators =
/// capper_reservoir - n_cappers; uncapped plus ends = polymers.size() - n_cappers.
/// Filament indices are not stable: denucleate() erases from the middle of `polymers` and split() appends the new
/// piece at the back, so an index is only valid until the next mutation.
class BaseVState
{
public:
    unsigned int n_gtp {0};  ///< GTP monomers in all filaments (including sequestered complexes)
    unsigned int n_gdp {0};  ///< GDP monomers in all filaments
    unsigned int n_cappers {0};  ///< bound regulators: plus-end cappers and sequestered complexes
    unsigned int n_sequestrated {0};  ///< sequestered complexes

    unsigned int monomer_reservoir{0};  ///< total FtsZ (input monomer_reservoir; 0 = unlimited)
    unsigned int capper_reservoir{0};  ///< total regulators (input capper_reservoir; 0 = unlimited)
    unsigned int gtp_reservoir{0};  ///< legacy GTP-reservoir model (input gtp_reservoir)
    unsigned int dehydrolysed_gtp {0};  ///< legacy GTP-reservoir model: released GDP not yet recovered

    double time {0};  ///< simulated time
    std::vector<VPolymer> polymers;

    virtual ~BaseVState() = default;
    /// Flush and close the files the state writes; called at the end of GillespieSolver::run.
    virtual void finish(){};

    /// Add a GTP monomer at the plus end of filament p_index.
    virtual void grow_end(unsigned int p_index) = 0;
    /// Add a GTP monomer at the minus end (only second_order_start_growth and equilibrium_filament).
    virtual void grow_start(unsigned int p_index) = 0;
    /// Remove the minus-end monomer.
    virtual void shrink_start(unsigned int p_index) = 0;
    /// Remove the plus-end monomer (or capper).
    virtual void shrink_end(unsigned int p_index) = 0;
    /// Put a capper on the plus end; the caller makes sure it is uncapped.
    virtual void cap_end(unsigned int p_index) = 0;
    /// Turn the GTP monomer m_index of filament p_index into GDP.
    virtual void hydrolyse(unsigned int p_index, unsigned int m_index) = 0;
    /// Append a new filament [GTP, GTP].
    virtual void nucleate() = 0;
    /// Remove filament p_index and return its monomers and capper to the reservoirs.
    virtual void denucleate(unsigned int p_index) = 0;
    /// Append a new filament [GTP, capper]; with is_sequestration it is marked as a sequestered complex.
    virtual void nucleate_capped(bool is_sequestration=false) = 0;
    /// Break the bond between monomers m_index and m_index + 1; the plus-end piece is appended as a new filament.
    /// A break that would leave a single monomer or capper releases it instead (shrink_start / shrink_end), a broken
    /// dimer denucleates, and m_index = size - 1 (no bond) is refused with a message.
    virtual void split(unsigned int p_index, unsigned int m_index) = 0;
};

/// The basic state: mutates the filaments and keeps the global and per-filament counters.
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

/// GillespieState plus monomer lifetimes: lifetimes[p][m] is the time monomer m of filament p bound. Whenever a
/// monomer leaves a filament (shrinkage, denucleation) its lifetime is written to the lifetime file, except for
/// cappers and the members of sequestered complexes. Used with monomer_lifetimes and in every FRAP run.
class TimedGillespieState : public GillespieState
{
public:
    double last_lifetime {0};  ///< last lifetime computed
    std::vector<std::vector<double>> lifetimes;  ///< binding time per monomer, parallel to `polymers`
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
            output_format::write_binary<output_format::real_t>(this->lifetime_file, this->last_lifetime);
        }
        
        this->lifetimes[p_index].erase(this->lifetimes[p_index].begin());
        GillespieState::shrink_start(p_index);
    }

    void shrink_end(unsigned int p_index) override {
        this->last_lifetime = this->time - this->lifetimes[p_index].back();

        if (this->polymers[p_index].monomers.back() != 2 && !(this->polymers[p_index].is_sequestrated)) {
            output_format::write_binary<output_format::real_t>(this->lifetime_file, this->last_lifetime);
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
        this->lifetimes.push_back(std::vector<double>());
        this->lifetimes.back().push_back(this->time);
        this->lifetimes.back().push_back(this->time);
    }

    void denucleate(unsigned int p_index) override {
        // check all lifetimes for this polymer and write to file
        for (unsigned int i=0; i < this->lifetimes[p_index].size(); i++) {
            this->last_lifetime = this->time - this->lifetimes[p_index][i];

            if (this->polymers[p_index].monomers[i] != 2 && !(this->polymers[p_index].is_sequestrated)) {
                // only print non-capper lifetimes
                output_format::write_binary<output_format::real_t>(this->lifetime_file, this->last_lifetime);
            }
        }
        
        this->lifetimes[p_index].clear();
        this->lifetimes.erase(this->lifetimes.begin() + p_index);
        GillespieState::denucleate(p_index);
    }

    void nucleate_capped(bool is_sequestration=false) override {
        GillespieState::nucleate_capped(is_sequestration);
        this->lifetimes.push_back(std::vector<double>());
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
        this->lifetimes.push_back(std::vector<double>());
        for (unsigned int i = m_index + 1; i < this->lifetimes[p_index].size(); i++) {
            this->lifetimes.back().push_back(this->lifetimes[p_index][i]);
        }
        this->lifetimes[p_index].erase(
            this->lifetimes[p_index].begin() + m_index + 1,
            this->lifetimes[p_index].end()
        );
    }
};

/// TimedGillespieState plus a fluorescence flag per monomer. Monomers that bind are fluorescent, cappers and the
/// monomer of a sequestered complex are not; the FRAP solvers bleach by clearing all flags every frap_time.
/// write_fluorescence() appends (time, fluorescent count) to gillespie_frap_times.bin / gillespie_frap.bin, and the
/// count restricted to filaments of length >= L to gillespie_frap_limit<L>.bin, at every change of the count.
class FRAPGillespieState : public TimedGillespieState
{   
    public:
        unsigned int fluorescent_monomers {0};  ///< fluorescent monomers in all filaments
        std::vector<std::vector<uint8_t>> is_fluorescent;  ///< flag per monomer, parallel to `polymers`
        std::ofstream frap_file, frap_times_file;

        std::vector<unsigned int> fluorescence_limits;  ///< L of each gillespie_frap_limit<L>.bin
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

        /// Open gillespie_frap_limit<limit>.bin and write it with every FRAP entry from now on.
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

        /// Count the fluorescent monomers in filaments of length >= the limit (a full scan) and write the count.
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
            output_format::write_binary<output_format::fluorescence_t>(this->fluorescence_limit_files[limit_index], count);

            // std::printf("Wrote fluorescence limit %d count %d at time %f\n", limit, count, this->time);
        };

        /// Write one FRAP entry: time, total fluorescent count, and the count for every fluorescence limit.
        void write_fluorescence() {
            output_format::write_binary<output_format::real_t>(this->frap_times_file, this->time);
            output_format::write_binary<output_format::fluorescence_t>(this->frap_file, this->fluorescent_monomers);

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