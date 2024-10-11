# pragma once

# include "gillespie_states.h"
# include <cstdio>

class BaseRateCalulator { // TODO: my god, fix this typo
    public:
        float rate;
        BaseRateCalulator(float);
        virtual ~BaseRateCalulator(){}; // TODO: virtual destructor necessary? https://stackoverflow.com/questions/26550307/c-unique-ptr-and-polymorphism
        virtual int calculate_rate(std::unique_ptr<GillespieState>&, float*) = 0;
};

class ConstantRateCalculator : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override;
};

class MonomerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override;

};

class PolymerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override;

};

class UncappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override;
};

class CappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override;
};

class HydrolisedStartRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        unsigned int n_gdp_start {0};
        unsigned int p_index {0};
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override;
};

class HydrolysisRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override;
};

// classes for reservoir state
class BaseReservoirCalculator : public BaseRateCalulator {
    public:
        // Base class exposes a few handy functions that are used in reservoir calculators
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(std::unique_ptr<GillespieState>&, float*) override {
            std::printf("Calling a ReservoirRate using a GillespieState is not possibe");
            return 0;
        };
        virtual int calculate_rate(std::unique_ptr<ReservoirState>&, float*) = 0;
        int multiply_gtp_reservoir_rate(std::unique_ptr<ReservoirState>&, float*);
        int multiply_monomer_reservoir_rate(std::unique_ptr<ReservoirState>&, float*);
        int multiply_capper_reservoir_rate(std::unique_ptr<ReservoirState>&, float*);
};

class GTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class MonomerReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class CapperReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class MonomerGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class CapperGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class MonomerReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class CapperReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class MonomerGTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class CapperGTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class GTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class DenucleationRate : public BaseReservoirCalculator {
    public:
        unsigned int lenone_polymer_counter {0};
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};

class GTPRecoveryRate : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(std::unique_ptr<ReservoirState>&, float*) override;
};