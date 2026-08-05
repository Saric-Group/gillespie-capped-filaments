# pragma once

# include <memory>

# include "gillespie_states.h"
# include "rate_calculators.h"

class BaseReaction {
    public:
        std::unique_ptr<BaseRateCalulator> rate_calculator;
        BaseReaction() {};
        BaseReaction(std::unique_ptr<BaseRateCalulator>);
        virtual ~BaseReaction(){};
        virtual int react(BaseVState*, float*) = 0;
};

class Hydrolysis : public BaseReaction {
    protected:
        unsigned int gtp_counter {0};
        unsigned int p_index {0};
        unsigned int m_index {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, float*) override;
};

class EndCapping : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, float*) override;
};

class StartShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int gdp_start_counter {0};
        unsigned int n_gdp_start {0};
    public:
        StartShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, float*) override;
};

class EndGrowth : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, float*) override;
};

// multi-filament/reservoir reactions
class ReservoirReaction : public BaseReaction {
    public:
        ReservoirReaction() {};
        ReservoirReaction(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
};

class Nucleation : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, float*) override;
};

class Denucleation : public ReservoirReaction {
    protected:
        unsigned int p_index {0};
        unsigned int lentwo_polymer_counter {0};
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, float*) override;
};

class RecoverGTP : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, float*) override;
};

class GTPReservoirStartShrinkage : public StartShrinkage{
    public:
        GTPReservoirStartShrinkage(std::unique_ptr<BaseRateCalulator> rate_calculator) : StartShrinkage(std::move(rate_calculator)) {};
        int react(BaseVState*, float*) override;
};

class Splitting : public BaseReaction {
    protected:
        unsigned int site_index {0};
        unsigned int m_index {0};
        unsigned int p_index {0};
        unsigned int n_sites {0};
    public:
        using BaseReaction::BaseReaction;
        int react(BaseVState*, float*) override;
};

class Sequestration : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(BaseVState*, float*) override;
};

class StartGrowth : public BaseReaction {
    // protected:
    //     unsigned int p_index {0};
    public:
        StartGrowth(std::unique_ptr<BaseRateCalulator> rate_calculator) : BaseReaction(std::move(rate_calculator)) {};
        int react(BaseVState*, float*) override;
};