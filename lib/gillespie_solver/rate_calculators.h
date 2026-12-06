# pragma once
/// Rate calculators: each gives the total rate of one reaction in the current state, rate constant × number of
/// eligible sites (× free fractions of the reservoirs). Recomputed for every reaction in every step.
///
/// Notation below: k = `rate`, F = free monomers = monomer_reservoir - (n_gtp + n_gdp), Ñ = monomer_reservoir,
/// R = free regulators = capper_reservoir - n_cappers, Ñ_reg = capper_reservoir, N_fil = polymers.size(),
/// N_u = uncapped plus ends = N_fil - n_cappers, K = poly_mono_fraction. Which calculator a run mode uses for which
/// reaction: populate_reactions in multi_filament.cpp / equilibrium_filament.cpp, rates in docs/model.md.

# include "gillespie_states.h"
# include <cstdio>

/// Base of all rate calculators (the class name keeps its historical spelling).
class BaseRateCalulator {
    public:
        double rate;  ///< rate constant k
        BaseRateCalulator(double);
        virtual ~BaseRateCalulator(){};
        /// Write the total rate to *out; return 0 on failure (the step then fails).
        virtual int calculate_rate(BaseVState*, double*) = 0;
};

/// k.
class ConstantRateCalculator : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · (n_gtp + n_gdp + n_cappers).
class MonomerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;

};

/// k · N_fil.
class PolymerDependentRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;

};

/// k · N_u.
class UncappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · n_cappers.
class CappedEndRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · (filaments longer than 2 with GDP at the minus end): minus-end shrinkage. Scans all filaments; must count the
/// same sites as StartShrinkage::react.
class HydrolisedStartRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        unsigned int n_gdp_start {0};
        unsigned int p_index {0};
        int calculate_rate(BaseVState*, double*) override;
};

/// k · n_gtp.
class HydrolysisRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · (n_gtp + n_gdp + n_cappers - N_fil): one site per bond, including the bond to a capper.
class SplittingRate : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        int calculate_rate(BaseVState*, double*) override;
};

/// Base of the calculators that scale with the free fraction of a reservoir. The helpers multiply *out in place.
class BaseReservoirCalculator : public BaseRateCalulator {
    public:
        using BaseRateCalulator::BaseRateCalulator;
        /// *out ×= free GTP fraction of the legacy GTP reservoir.
        int multiply_gtp_reservoir_rate(BaseVState*, double*);
        /// *out ×= F / Ñ.
        int multiply_monomer_reservoir_rate(BaseVState*, double*);
        /// *out ×= R / Ñ_reg.
        int multiply_capper_reservoir_rate(BaseVState*, double*);
};

/// k · free GTP fraction (legacy GTP-reservoir model).
class GTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · F / Ñ: first-order nucleation. 0 if exactly one free monomer is left.
class MonomerReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · R / Ñ_reg.
class CapperReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · F / Ñ · free GTP fraction (legacy GTP-reservoir model).
class MonomerGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · R / Ñ_reg · free GTP fraction (legacy GTP-reservoir model).
class CapperGTPReservoir : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k / K · F² / Ñ: second-order nucleation, the paper's nucleation. 0 if exactly one free monomer is left.
///
/// As in Corbin & Erickson 2020, "A Unified Model for Treadmilling and Nucleation of Single-Stranded FtsZ
/// Protofilaments" (https://github.com/laurcor55/TreadmillModel, lib/gillespie/determineTau.m). K = poly_mono_fraction
/// is the ratio of free monomers in the monomer state to those in the nucleation-competent state; the reciprocal is
/// stored.
class MonomerReservoirSecondOrder: public BaseReservoirCalculator {
    public:
        double poly_mono_fraction_rec;
        MonomerReservoirSecondOrder(double rate, double poly_mono_fraction): BaseReservoirCalculator(rate), poly_mono_fraction_rec(1./poly_mono_fraction) {}
        int calculate_rate(BaseVState*, double*) override;
};

/// k / K · F · N_fil / Ñ: minus-end growth on any filament (second_order_start_growth; not used in the paper).
class StartGrowthSecondOrder: public BaseReservoirCalculator {
    public:
        double poly_mono_fraction_rec;
        StartGrowthSecondOrder(double rate, double poly_mono_fraction): BaseReservoirCalculator(rate), poly_mono_fraction_rec(1./poly_mono_fraction) {}
        int calculate_rate(BaseVState*, double*) override;
};

/// k / K · R · F / Ñ: sequestration, the formation of a [GTP, capper] complex. For the relation to the paper's K_seq
/// see docs/model.md.
class CapperMonomerReservoirSecondOrder: public BaseReservoirCalculator {
    public:
        double poly_mono_fraction_rec;
        CapperMonomerReservoirSecondOrder(double rate, double poly_mono_fraction): BaseReservoirCalculator(rate), poly_mono_fraction_rec(1./poly_mono_fraction) {}
        int calculate_rate(BaseVState*, double*) override;
};

/// k · N_u · F / Ñ: plus-end growth with a monomer reservoir.
class MonomerReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · N_u · R / Ñ_reg: capping with a regulator reservoir.
class CapperReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · N_u · F / Ñ · free GTP fraction (legacy GTP-reservoir model).
class MonomerGTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · N_u · R / Ñ_reg · free GTP fraction (legacy GTP-reservoir model).
class CapperGTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · N_u · free GTP fraction (legacy GTP-reservoir model).
class GTPReservoirUncapped : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · (dimers whose minus end is not GTP). Scans all filaments; must count the same sites as Denucleation::react.
class DenucleationRate : public BaseReservoirCalculator {
    public:
        unsigned int lentwo_polymer_counter {0};
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};

/// k · dehydrolysed_gtp (legacy GTP-reservoir model).
class GTPRecoveryRate : public BaseReservoirCalculator {
    public:
        using BaseReservoirCalculator::BaseReservoirCalculator;
        int calculate_rate(BaseVState*, double*) override;
};