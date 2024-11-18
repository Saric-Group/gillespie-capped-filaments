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