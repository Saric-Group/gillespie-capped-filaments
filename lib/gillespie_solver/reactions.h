# pragma once

# include <memory>

/// Reactions: each owns the calculator of its total rate and, when chosen, picks one eligible site and applies a
/// state mutation (gillespie_states.h).
///
/// react() gets a uniform number u in [0, 1), multiplies it by the number of eligible sites n and walks the filaments,
/// firing at the first site whose running count exceeds u·n, so every site is equally likely. The rate calculator and
/// react() count the sites separately and must agree; if react() finds no site it returns 0 and the run stops with
/// "Reaction failed".

# include "gillespie_states.h"
# include "rate_calculators.h"

/// Base of all reactions.
class BaseReaction {
    public:
        std::unique_ptr<BaseRateCalulator> rate_calculator;  ///< gives this reaction's total rate
        BaseReaction() {};
        BaseReaction(std::unique_ptr<BaseRateCalulator>);
        virtual ~BaseReaction(){};
        /// Fire once, choosing the site with *randnum (uniform in [0, 1), overwritten); 1 on success, 0 on failure.
        virtual int react(BaseVState*, double*) = 0;
};

/// A random GTP monomer in any filament becomes GDP (scans all monomers).
class Hydrolysis : public BaseReaction {
    protected:
        unsigned int gtp_counter {0};
        unsigned int p_index {0};
        unsigned int m_index {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, double*) override;
};

/// A capper binds to a random uncapped plus end.
class EndCapping : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, double*) override;
};

/// The minus-end monomer of a random filament longer than 2 with GDP at the minus end is released.
class StartShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int gdp_start_counter {0};
        unsigned int n_gdp_start {0};
    public:
        StartShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, double*) override;
};

/// A GTP monomer is added to a random uncapped plus end.
class EndGrowth : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, double*) override;
};

/// Base of the reactions that draw on the reservoirs and need no site.
class ReservoirReaction : public BaseReaction {
    public:
        ReservoirReaction() {};
        ReservoirReaction(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
};

/// A new filament [GTP, GTP].
class Nucleation : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, double*) override;
};

/// A random dimer whose minus end is not GTP is removed (its monomers and capper return to the reservoirs).
class Denucleation : public ReservoirReaction {
    protected:
        unsigned int p_index {0};
        unsigned int lentwo_polymer_counter {0};
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, double*) override;
};

/// Legacy GTP-reservoir model: one released GDP is recharged.
class RecoverGTP : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, double*) override;
};

/// StartShrinkage that also counts the released GDP for RecoverGTP (legacy GTP-reservoir model).
class GTPReservoirStartShrinkage : public StartShrinkage{
    public:
        GTPReservoirStartShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : StartShrinkage(std::move(rate_calculator)) {};
        int react(BaseVState*, double*) override;
};

/// A random bond breaks (severing); see BaseVState::split for the special cases at the ends.
class Splitting : public BaseReaction {
    protected:
        unsigned int site_index {0};
        unsigned int m_index {0};
        unsigned int p_index {0};
        unsigned int n_sites {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, double*) override;
};

/// A new sequestered complex [GTP, capper].
class Sequestration : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, double*) override;
};

/// A GTP monomer is added at the minus end of a random filament (second_order_start_growth).
class StartGrowth : public BaseReaction {
    public:
        StartGrowth(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, double*) override;
};