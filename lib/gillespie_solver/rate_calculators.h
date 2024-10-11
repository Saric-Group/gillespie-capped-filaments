# pragma once

# include "gillespie_states.h"
# include <cstdio>

class BaseRateCalulator { // TODO: my god, fix this typo
    public:
        float rate;
        BaseRateCalulator(float);
        virtual ~BaseRateCalulator(){}; // TODO: should I implement a purely virtual destructor here? https://stackoverflow.com/questions/26550307/c-unique-ptr-and-polymorphism
        virtual int calculate_rate(GillespieState&, float*) = 0;
};

class ConstantRateCalculator : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState&, float*) override;
};

class MonomerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState&, float*) override;

};

class PolymerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState&, float*) override;

};

class UncappedEndRate : public BaseRateCalulator {
    private:
        unsigned int p_index{0};
        unsigned int n_uncapped{0};
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState&, float*) override;
};

class CappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState&, float*) override;
};

class HydrolisedStartRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        unsigned int n_gdp_start {0};
        unsigned int p_index {0};
        int calculate_rate(GillespieState&, float*) override;
};

class HydrolysisRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(GillespieState&, float*) override;
};

// classes for reservoir state
class BaseReservoirCalculator : public BaseRateCalulator {
    public:
        // Base class exposes a few handy functions that are used in reservoir calculators
        using BaseRateCalulator::BaseRateCalulator;
        int multiply_gtp_reservoir_rate(GillespieState&, float*);
        int multiply_monomer_reservoir_rate(GillespieState&, float*);
        int multiply_capper_reservoir_rate(GillespieState&, float*);
};

class GTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class MonomerReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class CapperReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class MonomerGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class CapperGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class MonomerReservoirUncapped : public BaseReservoirCalculator {
    private:
        unsigned int p_index{0};
        unsigned int n_uncapped{0};
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class CapperReservoirUncapped : public BaseReservoirCalculator {
    private:
        unsigned int p_index{0};
        unsigned int n_uncapped{0};
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class MonomerGTPReservoirUncapped : public BaseReservoirCalculator {
    private:
        unsigned int p_index{0};
        unsigned int n_uncapped{0};
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class CapperGTPReservoirUncapped : public BaseReservoirCalculator {
    private:
        unsigned int p_index{0};
        unsigned int n_uncapped{0};
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class GTPReservoirUncapped : public BaseReservoirCalculator {
    private:
        unsigned int p_index{0};
        unsigned int n_uncapped{0};
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class DenucleationRate : public BaseReservoirCalculator {
    public:
        unsigned int lenone_polymer_counter {0};
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};

class GTPRecoveryRate : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(GillespieState&, float*) override;
};