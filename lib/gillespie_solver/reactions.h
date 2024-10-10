# pragma once

# include <memory>

# include "gillespie_states.h"
# include "rate_calculators.h"

class BaseReaction {
    public:
        std::unique_ptr<BaseRateCalulator> rate_calculator;
        BaseReaction(std::unique_ptr<BaseRateCalulator>);
        virtual ~BaseReaction(){};
        virtual int react(GillespieState&, float*) = 0;
};

class Hydrolysis : public BaseReaction {
    protected:
        unsigned int gtp_counter {0};
        unsigned int p_index {0};
        unsigned int m_index {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState&, float*) override;
};

class EndCapping : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState&, float*) override;
};

class StartShrinkage : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int gdp_start_counter {0};
        unsigned int n_gdp_start {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState&, float*) override;
};

class EndGrowth : public BaseReaction {
    protected:
        unsigned int p_index {0};
        unsigned int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState&, float*) override;
};

// multi-filament/reservoir reactions
class ReservoirReaction : public BaseReaction {
    public:
        int react(GillespieState&, float*) override {
            std::printf("Calling a ReservoirReaction using a GillespieState is not possibe");
            return 0;
        };
        using BaseReaction::BaseReaction;
        virtual int react(ReservoirState&, float*) = 0;
};

class Nucleation : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(ReservoirState&, float*) override;
};

class Denucleation : public ReservoirReaction {
    protected:
        unsigned int p_index {0};
        unsigned int lenone_polymer_counter {0};
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(ReservoirState&, float*) override;
};

class RecoverGTP : public ReservoirReaction {
    public:
        using ReservoirReaction::ReservoirReaction;
        int react(ReservoirState&, float*) override;
};

class GTPReservoirStartShrinkage : public StartShrinkage {
    public:
        using StartShrinkage::StartShrinkage;
        int react(ReservoirState&, float*);
};