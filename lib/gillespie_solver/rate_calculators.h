# include "gillespie_states.h"

class BaseRateCalulator {
    public:
        double rate;
        BaseRateCalulator(double);
        ~BaseRateCalulator();
        virtual int calculate_rate(GillespieState*, double*) = 0;
};

class ConstantRateCalculator : public BaseRateCalulator {
    public:
        int calculate_rate(GillespieState*, double*) override;
};

class MonomerDependentRate : public BaseRateCalulator {
    public:
        int calculate_rate(GillespieState*, double*) override;

};

class PolymerDependentRate : public BaseRateCalulator {
    public:
        int calculate_rate(GillespieState*, double*) override;

};

class UncappedEndRate : public BaseRateCalulator {
    public:
        int calculate_rate(GillespieState*, double*) override;
};

class CappedEndRate : public BaseRateCalulator {
    public:
        int calculate_rate(GillespieState*, double*) override;
};

class HydrolisedStartRate : public BaseRateCalulator {
    public:
        int n_gdp_start {0};
        int p_index {0};
        int calculate_rate(GillespieState*, double*) override;
};
