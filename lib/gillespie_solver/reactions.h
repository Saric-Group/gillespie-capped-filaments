# pragma once

# include "gillespie_states.h"
# include "rate_calculators.h"

class BaseReaction {
    public:
        BaseRateCalulator* rate_calculator;
        BaseReaction(BaseRateCalulator*);
        ~BaseReaction(){};
        virtual int react(GillespieState*, float*) = 0;
};

class Hydrolysis : public BaseReaction {
    protected:
        int gtp_counter {0};
        int p_index {0};
        int m_index {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState*, float*) override;
};

class EndCapping : public BaseReaction {
    protected:
        int p_index {0};
        int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState*, float*) override;
};

class StartShrinkage : public BaseReaction {
    protected:
        int p_index {0};
        int gdp_start_counter {0};
        int n_gdp_start {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState*, float*) override;
};

class EndGrowth : public BaseReaction {
    protected:
        int p_index {0};
        int uncapped_counter {0};
    public:
        using BaseReaction::BaseReaction;
        int react(GillespieState*, float*) override;
};