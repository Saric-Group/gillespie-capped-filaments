from dataclasses import dataclass, asdict
from pathlib import Path
import ctypes

import numpy as np

class CGCAnalysis:
    def __init__(self):
        pass

    @staticmethod
    def load_length_file(file_path: Path) -> list[list[int]]:
        """Generate a list of lists of polymer lengths from the binary cgc_filaments creates.

        Args:
            file_path (Path): Binary file. Format: <length of frame>, n * <length of polymer> ... 

        Returns:
            list[list[int]]: Polymer lengths per frame.
        """
        flattened_lengths = np.fromfile(file_path, dtype=ctypes.c_uint64)
        lengths_per_frame = []

        entry_counter = 0
        while entry_counter < flattened_lengths.size:
            len_frame = flattened_lengths[entry_counter]
            entry_counter += 1
            polymer_lengths = []
            for ii_polymer in range(len_frame):
                polymer_lengths.append(int(flattened_lengths[entry_counter]))
                entry_counter += 1
            lengths_per_frame.append(polymer_lengths)

        return lengths_per_frame
    
    @staticmethod
    def load_timestep_file(file_path: Path):
        return np.fromfile(file_path, dtype=ctypes.c_float)
    
    @staticmethod
    def load_process_file(file_path: Path):
        return np.fromfile(file_path, dtype=ctypes.c_uint)
    
@dataclass
class SingleFilamentParameters:
    hydrolysis_rate: float
    addition_rate: float
    dissociation_rate: float
    sim_time: float

    capping_rate: float = None

    rng_seed: int = None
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
    
    capping_rate: float = None
    nucleation_rate: float = None
    denucleation_rate: float = None

    monomer_reservoir: int = None
    capper_reservoir: float = None
    gtp_reservoir: int = None
    gtp_recovery_rate: float = None

    rng_seed: int = None
    print_interval: float = None
    monomer_lifetimes: bool = None
    lifetime_filename: str = None

    run_mode: str = 'multi_filament'

    def to_dict(self):
        return {k: v for k, v in asdict(self).items() if v is not None}