from dataclasses import dataclass, asdict
import json
from pathlib import Path
import ctypes

import numpy as np

class CGCAnalysis:
    def __init__(self):
        pass

    @staticmethod
    def _get_length_mmap(file_path: Path):
        return np.memmap(file_path, dtype=ctypes.c_uint64)

    @staticmethod
    def get_frame_indices(len_file_path: Path):
        flat_length_array = CGCAnalysis._get_length_mmap(len_file_path)

        frame_indices = []
        entry_counter = 0
        while entry_counter < flat_length_array.size:
            frame_indices.append(entry_counter)

            entry_counter += 1 + flat_length_array[entry_counter]

        return np.asarray(frame_indices, dtype=np.int32)
    
    @staticmethod
    def _get_frame_iterator(file_path: Path, step: int=1):
        flat_length_array = CGCAnalysis._get_length_mmap(file_path)

        entry_counter = 0
        while entry_counter < flat_length_array.size:
            len_frame = flat_length_array[entry_counter]

            yield flat_length_array[entry_counter+1:entry_counter+1+len_frame]

            entry_counter += 1 + len_frame

    @staticmethod
    def load_length_file(file_path: Path, step: int=1) -> list[list[int]]:
        """Generate a list of lists of polymer lengths from the binary cgc_filaments creates.

        Args:
            file_path (Path): Binary file. Format: <length of frame>, n * <length of polymer> ... 

        Returns:
            list[list[int]]: Polymer lengths per frame.
        """
        return [
            frame for ii_frame, frame in enumerate(CGCAnalysis._get_frame_iterator(file_path)) if ((ii_frame%step) == 0)
        ]
    
    @staticmethod
    def load_single_filament_length_file(file_path: Path, start: int=0, stop: int=None, step: int=1) -> list[int]:
        length_mmap = CGCAnalysis._get_length_mmap(file_path)[1::2][start:stop:step]
        flat_lengths = np.zeros(len(length_mmap), dtype=int)
        flat_lengths[:] = length_mmap[:]
        return flat_lengths

    @staticmethod
    def extract_polymer_counts(length_file_path: Path) -> np.ndarray[int]:    
        return [len(frame) for frame in CGCAnalysis._get_frame_iterator(length_file_path)]
    
    @staticmethod
    def extract_mean_length(length_file_path: Path, min_length: int=0) -> np.ndarray[float]:
        return np.mean([
            np.mean(lengths[lengths>=min_length]) if len(lengths[lengths>=min_length]) > 0 else 0 for lengths in CGCAnalysis._get_frame_iterator(
                length_file_path
            )
        ])
    
    @staticmethod
    def extract_monomers_per_frame(length_file_path: Path, min_length: int=0) -> np.ndarray[int]:
        return np.array([
            np.sum(lengths[lengths >= min_length]) if len(lengths[lengths >= min_length]) > 0 else 0 for lengths in CGCAnalysis._get_frame_iterator(
                length_file_path
            )
        ], dtype=np.int32)
    
    @staticmethod
    def _get_timestep_mmap(file_path: Path):
        return np.memmap(file_path, dtype=ctypes.c_float)

    @staticmethod
    def load_timestep_file(file_path: Path):
        return np.fromfile(file_path, dtype=ctypes.c_float)
    
    @staticmethod
    def load_interval_times_file(file_path: Path):
        return np.fromfile(file_path, dtype=ctypes.c_longdouble)
    
    @staticmethod
    def _get_process_mmap(file_path: Path):
        return np.memmap(file_path, dtype=ctypes.c_uint)

    @staticmethod
    def load_process_file(file_path: Path):
        return np.fromfile(file_path, dtype=ctypes.c_uint)
    
    @staticmethod
    def print_directory_progress(
        run_directory: Path, 
        param_file_name: str = 'cgc_input.json',
        timestep_file_name: str = 'timestep.bin'
    ):
        parameters = json.load((run_directory / param_file_name).open('r'))
        timesteps = CGCAnalysis.load_timestep_file(run_directory / 'timestep.bin')
        max_time = parameters['sim_time']
        current_step = np.sum(timesteps)
        mean_step = np.mean(timesteps)

        print(f"Progress: {current_step:.2f} / {max_time:.2f} ({(current_step/max_time)*100:.2f}%)")
        print(f"Mean step time: {mean_step:.2f} seconds")
    
    @staticmethod
    def gtpase_activity(timesteps_path: Path, reactions_path: Path, n_last=None):
        dts = CGCAnalysis._get_timestep_mmap(timesteps_path)
        reactions = CGCAnalysis._get_process_mmap(reactions_path)

        if n_last is not None:
            dts = dts[-n_last:]
            reactions = reactions[-n_last:]
        
        n_reactions = np.max(reactions)+1
        effective_rates = np.zeros(n_reactions, dtype=np.float64)
        for reaction_index in range(n_reactions):
            effective_rates[reaction_index] = 1/np.mean(
                np.diff(np.cumsum(
                    dts
                )[reactions == reaction_index]
            ))
        
        return effective_rates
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
    
    capping_rate: None |float = None
    nucleation_rate: None |float = None
    denucleation_rate: None |float = None

    monomer_reservoir: None |int = None
    capper_reservoir: None |float = None
    poly_mono_fraction: None |float = None
    sequestration_rate: None |float = None
    splitting_rate: None |float = None
    gtp_reservoir: None |int = None
    gtp_recovery_rate: None |float = None

    rng_seed: None |int = None
    print_interval: None |float = None
    monomer_lifetimes: None |bool = None
    lifetime_filename: None |str = None
    frap_time: None | float = None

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
    monomer_lifetimes: None | bool = None
    lifetime_filename: None | str = None
    frap_time: None | float = None

    run_mode: str = 'equilibrium_filament'

    def to_dict(self):
        return {k: v for k, v in asdict(self).items() if v is not None}
    
    @classmethod
    def from_file(cls, file_path: Path):
        with open(file_path, 'r') as file:
            param_dict = json.load(file)
        
        return cls(**param_dict)