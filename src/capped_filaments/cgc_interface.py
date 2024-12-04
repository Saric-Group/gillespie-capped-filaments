from dataclasses import dataclass, asdict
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
    def _get_frame_iterator(file_path: Path):
        flat_length_array = CGCAnalysis._get_length_mmap(file_path)

        entry_counter = 0
        while entry_counter < flat_length_array.size:
            len_frame = flat_length_array[entry_counter]
            entry_counter += 1
            polymer_lengths = []
            for _ in range(len_frame):
                polymer_lengths.append(int(flat_length_array[entry_counter]))
                entry_counter += 1
            yield polymer_lengths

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
    def extract_polymer_counts(length_file_path: Path) -> np.ndarray[int]:    
        return [len(frame) for frame in CGCAnalysis._get_frame_iterator(length_file_path)]
    
    @staticmethod
    def _traverse_length_file(file_path: Path):
        with open(file_path, 'rb') as file:
            while True:
                length_bytes = file.read(8)
                if not length_bytes:
                    break
                len_frame = ctypes.c_uint64.from_buffer_copy(length_bytes).value
                lengths_per_frame = []
                for _ in range(len_frame):
                    length_bytes = file.read(8)
                    if not length_bytes:
                        raise ValueError('Unexpected end of file in length file %s' % file_path)
                    lengths_per_frame.append(
                        ctypes.c_uint64.from_buffer_copy(length_bytes).value
                    )
                yield lengths_per_frame
    
    @staticmethod
    def bitwise_extract_polymer_counts(length_file_path: Path) -> np.ndarray[int]:
        lengths_per_frame = []
        for lengths_per_frame_per_polymer in CGCAnalysis._traverse_length_file(length_file_path):
            lengths_per_frame.append(len(lengths_per_frame_per_polymer))
        return lengths_per_frame

    @staticmethod
    def bitwise_load_length_file(file_path: Path, step: int=1) -> list[list[int]]:
        lengths_per_frame_per_polymer = []
        for ii_frame, lengths_per_frame in enumerate(CGCAnalysis._traverse_length_file(file_path)):
            if ii_frame % step == 0:
                lengths_per_frame_per_polymer.append(lengths_per_frame)
        return lengths_per_frame_per_polymer
    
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