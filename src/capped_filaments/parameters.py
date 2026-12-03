"""Input parameters of ``cgcfilaments``: one dataclass per run mode.

``to_dict()`` drops every field that is ``None``, so the solver's default applies; write the result as ``cgc_input.json``.
Keys, defaults and meanings: ``docs/interface.md``.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path


@dataclass
class SingleFilamentParameters:
    hydrolysis_rate: float
    addition_rate: float
    dissociation_rate: float
    sim_time: float

    capping_rate: float = None

    rng_seed: int = None
    print_interval: float = None
    print_mode: str = None # 'standard' or 'visualise'
    monomer_lifetimes: bool = None
    lifetime_filename: str = None

    run_mode: str = 'single_filament'

    def to_dict(self):
        return {k: v for k, v in asdict(self).items() if v is not None}

@dataclass
class MultiFilamentParameters:
    hydrolysis_rate: float
    addition_rate: float
    dissociation_rate: float
    sim_time: float
    
    capping_rate: None |float = None
    nucleation_rate: None |float = None
    denucleation_rate: None |float = None

    monomer_reservoir: None |int = None
    capper_reservoir: None |float = None
    poly_mono_fraction: None |float = None
    sequestration_rate: None |float = None
    second_order_start_growth: None |bool = None
    splitting_rate: None |float = None
    gtp_reservoir: None |int = None
    gtp_recovery_rate: None |float = None

    rng_seed: None |int = None
    print_interval: None |float = None
    print_mode: None | str = None # 'standard' or 'visualise'
    monomer_lifetimes: None |bool = None
    lifetime_filename: None |str = None
    frap_time: None | float = None
    fluorescence_limits: None | list[int] = None

    run_mode: str = 'multi_filament'

    def to_dict(self):
        return {k: v for k, v in asdict(self).items() if v is not None}
    
    @classmethod
    def from_file(cls, file_path: Path):
        with open(file_path, 'r') as file:
            param_dict = json.load(file)
        
        return cls(**param_dict)

@dataclass
class EquilibriumFilamentParameters:
    addition_rate: float
    dissociation_rate: float
    monomer_reservoir: int
    sim_time: float

    wegner_multiplier: None | float = None # mult between on-rates on growing/shrinking end
    capping_rate: None | float = None # deactivates capping if not set or 0.
    nucleation_rate: None | float = None # automatically sets to addition rate if not set
    denucleation_rate: None | float = None # sets to dissociation rate automatically
    poly_mono_fraction: None | float = None # uses first order nucleation if no multiplicative factor is given
    capper_reservoir: None | int = None

    rng_seed: None | int = None
    print_interval: None | float = None
    print_mode: None | str = None # 'standard' or 'visualise'
    monomer_lifetimes: None | bool = None
    lifetime_filename: None | str = None
    frap_time: None | float = None
    fluorescence_limits: None | list[int] = None
    
    run_mode: str = 'equilibrium_filament'

    def to_dict(self):
        return {k: v for k, v in asdict(self).items() if v is not None}
    
    @classmethod
    def from_file(cls, file_path: Path):
        with open(file_path, 'r') as file:
            param_dict = json.load(file)
        
        return cls(**param_dict)
