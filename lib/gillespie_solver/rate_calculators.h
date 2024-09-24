# pragma once

# include "gillespie_states.h"
# include <cstdio>

class BaseRateCalulator {
    public:
        float rate;
        BaseRateCalulator(float);
        virtual ~BaseRateCalulator(){printf("BaseRateCalulator destroyed\n");};
        virtual int calculate_rate(GillespieState*, float*) = 0;
};

class ConstantRateCalculator : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState*, float*) override;
};

class MonomerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState*, float*) override;

};

class PolymerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState*, float*) override;

};

class UncappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState*, float*) override;
};

class CappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState*, float*) override;
};

class HydrolisedStartRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int n_gdp_start {0};
        int p_index {0};
        int calculate_rate(GillespieState*, float*) override;
};

class HydrolysisRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState*, float*) override;
};