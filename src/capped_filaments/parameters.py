"""Input parameters of ``cgcfilaments``: one dataclass per run mode.

``to_dict()`` drops every field that is ``None``, so the solver's default applies, and checks the result against
``input_keys.json`` (the solver's key definition); write it as ``cgc_input.json``. Keys, defaults and meanings: ``docs/interface.md``.

Example:
    ```python
    import json
    from capped_filaments.parameters import MultiFilamentParameters

    params = MultiFilamentParameters(addition_rate=44.0, dissociation_rate=7.03, hydrolysis_rate=34.3,
                                     poly_mono_fraction=757, monomer_reservoir=1000, sim_time=60.0, print_interval=0.1)
    with open("cgc_input.json", "w") as file:
        json.dump(params.to_dict(), file, indent=4)
    ```

Rates are in 1/s and times in s (any consistent unit works; the paper uses seconds). Symbols are those of ``docs/model.md``.
A field left at ``None`` gets the default listed for it, which is the solver's default (``input_keys.json``).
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
    """Input of ``run_mode: "single_filament"``: one filament without reservoirs, restarted when it is used up.

    Attributes:
        hydrolysis_rate: k_hyd, hydrolysis of one GTP monomer.
        addition_rate: k_on, growth at the plus end.
        dissociation_rate: k_off, loss of a GDP monomer at the minus end.
        sim_time: Simulated time.
        capping_rate: k_cap, capping of the uncapped plus end. Default 0 (no capping).
        rng_seed: Seed of the Mersenne Twister. Default 123.
        print_interval: Minimum simulated time between two output frames. Default 0 (a frame after every step).
        print_mode: ``"standard"`` (default) or ``"visualise"`` (also writes ``visualisation.txt``).
        monomer_lifetimes: Write ``gillespie_monomer_lifetimes.bin``. Default false.
        lifetime_filename: Name of the lifetime file. Default ``gillespie_monomer_lifetimes.bin``.
        run_mode: Fixed to ``"single_filament"``.
    """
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
        """The ``cgc_input.json`` content: every field that is not ``None``.

        Raises:
            ValueError: If the solver would refuse the input (see ``input_keys.validate``).
        """
        return _checked({k: v for k, v in asdict(self).items() if v is not None})

@dataclass
class MultiFilamentParameters:
    """Input of ``run_mode: "multi_filament"``: the model of the paper.

    Many treadmilling filaments draw from a finite pool of FtsZ monomers; optional regulators cap plus ends and
    sequester monomers. Reactions and rates: ``docs/model.md``. The reservoir sizes are converted to ``int`` on
    construction; a float that is not a whole number raises ``ValueError``.

    Attributes:
        hydrolysis_rate: k_hyd, hydrolysis of one GTP monomer in a filament.
        addition_rate: k_on, growth of an uncapped plus end.
        dissociation_rate: k_off, loss of a GDP monomer at the minus end.
        sim_time: Simulated time.
        capping_rate: k_cap, capping of an uncapped plus end. Default 0 (no capping reaction).
        nucleation_rate: k_nuc. Default 0, which means ``addition_rate``.
        denucleation_rate: Rate at which a dimer whose minus end is not GTP falls apart. Default 0, which means
            ``dissociation_rate``.
        monomer_reservoir: Ñ_FtsZ, total FtsZ. Default 0 (unlimited monomers: nucleation and growth are not scaled
            by the free fraction).
        capper_reservoir: Ñ_reg, total regulators. Default 0 (capping is not scaled by the free regulator fraction).
        poly_mono_fraction: K_nuc. ``> 0``: second-order nucleation with this constant; 0 (default): first order.
            Ignored without ``monomer_reservoir``.
        sequestration_rate: k_seq. Default 0 (no sequestration). Needs ``monomer_reservoir`` and
            ``poly_mono_fraction > 0``. The paper's K_seq corresponds to ``k_on * K_nuc / K_seq``, see ``docs/model.md``.
        second_order_start_growth: Growth at the minus end; needs ``poly_mono_fraction``. Default false. Not used in
            the paper.
        splitting_rate: k_sev, severing per bond. Default 0 (no severing).
        gtp_reservoir: Legacy GTP-reservoir model, not combinable with ``poly_mono_fraction``. Default 0. Not used in
            the paper.
        gtp_recovery_rate: Only with ``gtp_reservoir``. Default 0, which means ``hydrolysis_rate``.
        rng_seed: Seed of the Mersenne Twister. Default 123.
        print_interval: Minimum simulated time between two output frames. Default 0 (a frame after every step).
        print_mode: ``"standard"`` (default) or ``"visualise"`` (also writes ``visualisation.txt``).
        monomer_lifetimes: Write ``gillespie_monomer_lifetimes.bin``. Default false.
        lifetime_filename: Name of the lifetime file. Default ``gillespie_monomer_lifetimes.bin``.
        frap_time: ``> 0``: bleach all monomers every ``frap_time`` and write the FRAP files (and the lifetime
            file). Default 0.
        fluorescence_limits: L_min values: one extra FRAP file per value, counting only filaments of length ≥ L.
            Needs ``frap_time``. Default ``[]``.
        run_mode: Fixed to ``"multi_filament"``.
    """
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
        """The ``cgc_input.json`` content: every field that is not ``None``.

        Raises:
            ValueError: If the solver would refuse the input (see ``input_keys.validate``).
        """
        return _checked({k: v for k, v in asdict(self).items() if v is not None})
    
    @classmethod
    def from_file(cls, file_path: Path):
        """Load the parameters of an existing run from its ``cgc_input.json``.

        Raises:
            TypeError: If the file has a key that is not a field of this class.
        """
        with open(file_path, 'r') as file:
            param_dict = json.load(file)
        
        return cls(**param_dict)

@dataclass
class EquilibriumFilamentParameters:
    """Input of ``run_mode: "equilibrium_filament"``: filaments without hydrolysis that grow and shrink at both ends.

    Used to compare treadmilling with equilibrium polymers (``docs/model.md``). ``nucleation_rate``,
    ``denucleation_rate`` and ``fluorescence_limits`` have no effect in this mode (``IGNORED_KEYS``): they are kept
    so that old inputs still load, and ``to_dict()`` does not write them.

    Attributes:
        addition_rate: Growth at the plus end.
        dissociation_rate: Shrinkage at the minus end.
        monomer_reservoir: Total monomers (required in this mode).
        sim_time: Simulated time.
        wegner_multiplier: w: the opposite ends grow and shrink with ``addition_rate / w`` and
            ``dissociation_rate / w``. Default 10.
        capping_rate: Default 0 (no capping).
        nucleation_rate: No effect; nucleation uses ``addition_rate``.
        denucleation_rate: No effect.
        poly_mono_fraction: As in ``multi_filament``. Default 0 (first-order nucleation).
        capper_reservoir: Total regulators. Default 0: capping then has the constant total rate ``capping_rate``.
        rng_seed: Seed of the Mersenne Twister. Default 123.
        print_interval: Minimum simulated time between two output frames. Default 0 (a frame after every step).
        print_mode: ``"standard"`` (default) or ``"visualise"`` (also writes ``visualisation.txt``).
        monomer_lifetimes: Write ``gillespie_monomer_lifetimes.bin``. Default false.
        lifetime_filename: Name of the lifetime file. Default ``gillespie_monomer_lifetimes.bin``.
        frap_time: As in ``multi_filament``. Default 0.
        fluorescence_limits: No effect.
        run_mode: Fixed to ``"equilibrium_filament"``.
    """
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
        """The ``cgc_input.json`` content: every field that is not ``None`` and not in ``IGNORED_KEYS``.

        Raises:
            ValueError: If the solver would refuse the input (see ``input_keys.validate``).
        """
        return _checked({k: v for k, v in asdict(self).items() if v is not None and k not in self.IGNORED_KEYS})
    
    @classmethod
    def from_file(cls, file_path: Path):
        """Load the parameters of an existing run from its ``cgc_input.json``.

        Raises:
            TypeError: If the file has a key that is not a field of this class.
        """
        with open(file_path, 'r') as file:
            param_dict = json.load(file)
        
        return cls(**param_dict)
