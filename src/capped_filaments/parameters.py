"""Input parameters of ``cgcfilaments``: one dataclass per run mode.

``to_dict()`` drops every field that is ``None``, so the solver's default applies, and checks the result against
``input_keys.json`` (the solver's key definition); write it as ``cgc_input.json``. Keys, defaults and meanings: ``docs/interface.md``.
"""
from __future__ import annotations

import json
import numbers
from dataclasses import asdict, dataclass
from pathlib import Path

from . import input_keys


def _checked(config: dict) -> dict:
    """Raise ValueError if the solver would refuse this input (see input_keys.json); returns config unchanged."""
    errors, _ = input_keys.validate(config)
    if errors:
        raise ValueError("invalid cgc_input: " + "; ".join(errors))
    return config


def _as_count(value, name: str):
    """A reservoir size as int (the solver reads unsigned int): integral floats are converted, others rejected."""
    if value is None or isinstance(value, bool):
        return value
    if isinstance(value, numbers.Integral):
        value = int(value)
    elif isinstance(value, numbers.Real):
        if not float(value).is_integer():
            raise ValueError(f"{name} must be a whole number, got {value}")
        value = int(value)
    if value < 0:
        raise ValueError(f"{name} must not be negative, got {value}")
    return value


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
        return _checked({k: v for k, v in asdict(self).items() if v is not None})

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
    capper_reservoir: None |int = None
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

    def __post_init__(self):
        self.capper_reservoir = _as_count(self.capper_reservoir, "capper_reservoir")
        self.monomer_reservoir = _as_count(self.monomer_reservoir, "monomer_reservoir")
        self.gtp_reservoir = _as_count(self.gtp_reservoir, "gtp_reservoir")

    def to_dict(self):
        return _checked({k: v for k, v in asdict(self).items() if v is not None})
    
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
    # Ignored by the solver in this mode (see IGNORED_KEYS): accepted so that old inputs still load, never written.
    nucleation_rate: None | float = None
    denucleation_rate: None | float = None
    poly_mono_fraction: None | float = None # uses first order nucleation if no multiplicative factor is given
    capper_reservoir: None | int = None

    rng_seed: None | int = None
    print_interval: None | float = None
    print_mode: None | str = None # 'standard' or 'visualise'
    monomer_lifetimes: None | bool = None
    lifetime_filename: None | str = None
    frap_time: None | float = None
    fluorescence_limits: None | list[int] = None  # ignored by the solver in this mode, see IGNORED_KEYS
    
    run_mode: str = 'equilibrium_filament'

    IGNORED_KEYS = tuple(input_keys.ignored_keys("equilibrium_filament"))  # from input_keys.json

    def __post_init__(self):
        self.capper_reservoir = _as_count(self.capper_reservoir, "capper_reservoir")
        self.monomer_reservoir = _as_count(self.monomer_reservoir, "monomer_reservoir")

    def to_dict(self):
        return _checked({k: v for k, v in asdict(self).items() if v is not None and k not in self.IGNORED_KEYS})
    
    @classmethod
    def from_file(cls, file_path: Path):
        with open(file_path, 'r') as file:
            param_dict = json.load(file)
        
        return cls(**param_dict)
