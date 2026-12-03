# pragma once

# include "gillespie_states.h"
# include <cstdio>

class BaseRateCalulator { // TODO: my god, fix this typo
    public:
        double rate;
        BaseRateCalulator(double);
        virtual ~BaseRateCalulator(){}; // TODO: should I implement a purely virtual destructor here? https://stackoverflow.com/questions/26550307/c-unique-ptr-and-polymorphism
        virtual int calculate_rate(BaseVState*, double*) = 0;
};

class ConstantRateCalculator : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

class MonomerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;

};

class PolymerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;

};

class UncappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

class CappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

class HydrolisedStartRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        unsigned int n_gdp_start {0};
        unsigned int p_index {0};
        int calculate_rate(BaseVState*, double*) override;
};

class HydrolysisRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

class SplittingRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

// classes for reservoir state
class BaseReservoirCalculator : public BaseRateCalulator {
    public:
        // Base class exposes a few handy functions that are used in reservoir calculators
        using BaseRateCalulator::BaseRateCalulator;
        int multiply_gtp_reservoir_rate(BaseVState*, double*);
        int multiply_monomer_reservoir_rate(BaseVState*, double*);
        int multiply_capper_reservoir_rate(BaseVState*, double*);
};

class GTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class MonomerReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class CapperReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class MonomerGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class CapperGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class MonomerReservoirSecondOrder: public BaseReservoirCalculator {
    // monomer reservoir as in Corbin, Lauren C., and Harold P. Erickson. 2020. “A Unified Model for Treadmilling and Nucleation of Single-Stranded FtsZ Protofilaments.”
    // see also: https://github.com/laurcor55/TreadmillModel/blob/master/lib/gillespie/determineTau.m, line 68 (nucleate new PF)
    // second order dependence on monomer concentration, rate equal to monomer_fraction * n_monomers * k_on / K
    // where K is the multiplicative factor fraction of free polymer-state monomers vs. monomer-state monomers
    // so that K = n_free_mono / n_free_poly, K is called poly_mono_fraction, the reciprocal is stored since it's used for multiplication
    public:
        double poly_mono_fraction_rec;
        MonomerReservoirSecondOrder(double rate, double poly_mono_fraction): BaseReservoirCalculator(rate), poly_mono_fraction_rec(1./poly_mono_fraction) {}
        int calculate_rate(BaseVState*, double*) override;
};

class StartGrowthSecondOrder: public BaseReservoirCalculator {
    // rate of growth at the start of a polymer, therefore nucleation of a monomer at the start of a polymer
    // second order dependence on monomer concentration, rate equal to monomer_fraction * n_monomers * k_on / K
    // where K is the multiplicative factor fraction of free polymer-state monomers vs. monomer-state monomers
    // so that K = n_free_mono / n_free_poly, K is called poly_mono_fraction, the reciprocal is stored since it's used for multiplication
    public:
        double poly_mono_fraction_rec;
        StartGrowthSecondOrder(double rate, double poly_mono_fraction): BaseReservoirCalculator(rate), poly_mono_fraction_rec(1./poly_mono_fraction) {}
        int calculate_rate(BaseVState*, double*) override;
};

class CapperMonomerReservoirSecondOrder: public BaseReservoirCalculator {
    // rate of sequestration, therefore nucleation of a capper-bound monomer
    // see also: MonomerReservoirSecondOrder
    // second order dependence on capper concentration, rate equal to capper_fraction * n_monomers * k_on / K
    // where K is the multiplicative factor fraction of free polymer-state monomers vs. monomer-state monomers
    // so that K = n_free_mono / n_free_poly, K is called poly_mono_fraction, the reciprocal is stored since it's used for multiplication
    public:
        double poly_mono_fraction_rec;
        CapperMonomerReservoirSecondOrder(double rate, double poly_mono_fraction): BaseReservoirCalculator(rate), poly_mono_fraction_rec(1./poly_mono_fraction) {}
        int calculate_rate(BaseVState*, double*) override;
};

class MonomerReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class CapperReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class MonomerGTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class CapperGTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class GTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class DenucleationRate : public BaseReservoirCalculator {
    public:
        unsigned int lentwo_polymer_counter {0};
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

class GTPRecoveryRate : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};