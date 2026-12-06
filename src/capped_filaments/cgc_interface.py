"""Evaluations of ``cgcfilaments`` runs and the ``cgc_interface`` command line.

- ``CGCAnalysis``: readers for the binary output of one run directory and the evaluations that summarise it
  (``calculate_statistics``, ``calculate_mf_distributions``, ``calculate_effective_rates``, ``evaluate_frap``,
  ``calculate_temporal_spreads``). With ``dump=True`` they write their result to ``<run>/evaluations/``.
- ``CGCAnalysisCLI`` and ``cli``: the same evaluations as ``cgc_interface <command> -d <run>`` (installed with the
  package); these write by default (``--no-dump`` to only compute).
- ``CGCAnalysisUtilities.load_evaluations``: read everything in ``<run>/evaluations/`` back into one dict.

All binary files are read through ``capped_filaments.io``, so the dtypes come from the run's ``output_format.json``
(or the legacy table for older runs). The parameter classes are re-exported from ``capped_filaments.parameters``.
Output files and evaluation files are described in ``docs/interface.md`` and ``docs/pipeline.md``.
"""
import json
import os
from pathlib import Path

import click
import numpy as np
import pandas as pd

from . import io as cgc_io
# the parameter classes used to live here; re-exported so existing imports keep working
from .parameters import EquilibriumFilamentParameters, MultiFilamentParameters, SingleFilamentParameters  # noqa: F401


def _flush_file(file_handle):
    file_handle.flush()
    os.fsync(file_handle.fileno())

class CGCAnalysis:
    """Readers and evaluations for the output of one run directory; all methods are static.

    Frame files (``gillespie_lengths.bin``, ``gillespie_cappers.bin``, ``gillespie_sequestrated.bin``) are flat
    streams of frames ``[n, v_0, ..., v_{n-1}]``; the ``load_*_file`` readers split them into one array per frame.
    Filament indices in the capper and sequestered frames refer to the filament list of the same frame only.
    """
    def __init__(self):
        pass

    @staticmethod
    def _get_length_mmap(file_path: Path):
        return cgc_io.read_array(file_path, mmap=True)

    @staticmethod
    def get_frame_indices(len_file_path: Path):
        """Offset of each frame's header entry in a flat frame file.

        Args:
            len_file_path (Path): A frame file, usually ``gillespie_lengths.bin``.

        Returns:
            np.ndarray: int32 indices into the flat array, one per frame.
        """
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
        """Filament lengths per frame from ``gillespie_lengths.bin``.

        Lengths include a tip capper; sequestered complexes appear as filaments of length 2.

        Args:
            file_path (Path): Frame file. Format: ``n_filaments, L_0, ..., L_{n-1}`` per frame.
            step (int, optional): Keep every ``step``-th frame. Defaults to 1.

        Returns:
            list[np.ndarray]: One array of lengths per kept frame (views into a memory map).
        """
        return [
            frame for ii_frame, frame in enumerate(CGCAnalysis._get_frame_iterator(file_path)) if ((ii_frame%step) == 0)
        ]

    @staticmethod
    def load_capper_file(file_path: Path, step: int=1) -> list[list[int]]:
        """Indices of the capped filaments per frame from ``gillespie_cappers.bin``.

        Sequestered complexes count as capped. Indices refer to the filament list of the same frame.

        Args:
            file_path (Path): Frame file. Format: ``n_capped, i_0, ...`` per frame.
            step (int, optional): Keep every ``step``-th frame. Defaults to 1.

        Returns:
            list[np.ndarray]: One array of filament indices per kept frame.
        """
        return [
            frame for ii_frame, frame in enumerate(CGCAnalysis._get_frame_iterator(file_path)) if ((ii_frame%step) == 0)
        ]

    @staticmethod
    def load_sequestration_file(file_path: Path, step: int=1) -> list[list[int]]:
        """Indices of the sequestered complexes per frame from ``gillespie_sequestrated.bin``.

        Args:
            file_path (Path): Frame file. Format: ``n_sequestered, i_0, ...`` per frame.
            step (int, optional): Keep every ``step``-th frame. Defaults to 1.

        Returns:
            list[np.ndarray]: One array of filament indices per kept frame.
        """
        return [
            frame for ii_frame, frame in enumerate(CGCAnalysis._get_frame_iterator(file_path)) if ((ii_frame%step) == 0)
        ]
    
    @staticmethod
    def load_single_filament_length_file(file_path: Path, start: int=0, stop: int=None, step: int=1) -> list[int]:
        """Lengths of a ``single_filament`` run, one per frame.

        Assumes every frame holds exactly one filament (``[1, L]``), so the lengths are every second entry.

        Args:
            file_path (Path): ``gillespie_lengths.bin`` of a single-filament run.
            start (int, optional): First frame. Defaults to 0.
            stop (int, optional): End of the frame slice. Defaults to None (all).
            step (int, optional): Keep every ``step``-th frame. Defaults to 1.

        Returns:
            np.ndarray: Integer lengths.
        """
        length_mmap = CGCAnalysis._get_length_mmap(file_path)[1::2][start:stop:step]
        flat_lengths = np.zeros(len(length_mmap), dtype=int)
        flat_lengths[:] = length_mmap[:]
        return flat_lengths

    @staticmethod
    def extract_polymer_counts(length_file_path: Path) -> np.ndarray[int]:    
        """Number of filaments per frame (including sequestered complexes), as a list."""
        return [len(frame) for frame in CGCAnalysis._get_frame_iterator(length_file_path)]
    
    @staticmethod
    def extract_mean_length(length_file_path: Path, min_length: int=0) -> np.ndarray[float]:
        """Mean filament length over all frames.

        Each frame contributes the mean length of its filaments with length ≥ ``min_length`` (0 if there are none);
        the result is the unweighted mean of these per-frame values.

        Returns:
            float: Mean length.
        """
        return np.mean([
            np.mean(lengths[lengths>=min_length]) if len(lengths[lengths>=min_length]) > 0 else 0 for lengths in CGCAnalysis._get_frame_iterator(
                length_file_path
            )
        ])
    
    @staticmethod
    def extract_monomers_per_frame(length_file_path: Path, min_length: int=0) -> np.ndarray[int]:
        """Total length of the filaments with length ≥ ``min_length``, per frame (int32 array).

        Lengths include tip cappers, so this counts cappers on those filaments as well.
        """
        return np.array([
            np.sum(lengths[lengths >= min_length]) if len(lengths[lengths >= min_length]) > 0 else 0 for lengths in CGCAnalysis._get_frame_iterator(
                length_file_path
            )
        ], dtype=np.int32)

    @staticmethod
    def extract_cappers_per_frame(cappers_file_path: Path) -> np.ndarray[int]:
        """Number of entries per frame of a frame file (int32 array); for ``gillespie_cappers.bin`` the bound regulators."""
        return np.array([
            len(frame) for frame in CGCAnalysis._get_frame_iterator(cappers_file_path)
        ], dtype=np.int32)
    
    @staticmethod
    def extract_sequestrated_per_frame(sequestrated_file_path: Path) -> np.ndarray[int]:
        """Number of sequestered complexes per frame from ``gillespie_sequestrated.bin`` (int32 array)."""
        return np.array([
            len(frame) for frame in CGCAnalysis._get_frame_iterator(sequestrated_file_path)
        ], dtype=np.int32)

    def _get_timestep_mmap(file_path: Path):
        return cgc_io.read_array(file_path, mmap=True)

    @staticmethod
    def load_timestep_file(file_path: Path):
        """Read a flat per-step or per-event file, e.g. ``gillespie_timesteps.bin`` (dt of every step).

        The dtype comes from the run's output format, so this also reads the lifetime file correctly.
        """
        return cgc_io.read_array(file_path)
    
    @staticmethod
    def load_interval_times_file(file_path: Path):
        """Simulated time of every frame from ``gillespie_interval_times.bin`` (float64)."""
        return cgc_io.read_array(file_path)
    
    @staticmethod
    def _get_process_mmap(file_path: Path):
        return cgc_io.read_array(file_path, mmap=True)

    @staticmethod
    def load_process_file(file_path: Path):
        """Reaction id of every step from ``gillespie_process.bin``; ids are listed in ``docs/model.md``."""
        return cgc_io.read_array(file_path)
    
    @staticmethod
    def print_directory_progress(
        run_directory: Path, 
        param_file_name: str = 'cgc_input.json',
        timestep_file_name: str = 'gillespie_timesteps.bin'
    ):
        """Print how far a (running) simulation has got: summed time steps against ``sim_time``, and the mean step."""
        run_directory = Path(run_directory)
        parameters = json.load((run_directory / param_file_name).open('r'))
        timesteps = CGCAnalysis.load_timestep_file(run_directory / timestep_file_name)
        max_time = parameters['sim_time']
        current_step = np.sum(timesteps)
        mean_step = np.mean(timesteps)

        print(f"Progress: {current_step:.2f} / {max_time:.2f} ({(current_step/max_time)*100:.2f}%)")
        print(f"Mean step time: {mean_step:.2f} seconds")
    
    @staticmethod
    def calculate_effective_rates(run_directory: Path, n_last=None, dump: bool = False):
        """Calculate effective rates from gillespie simulation output.

        The effective rate of a reaction id is 1 / (mean simulated time between two firings of that reaction).
        With ``dump`` the result is written to ``evaluations/effective_rates.csv``.
        
        Args:
            run_directory (Path): Directory containing gillespie_timesteps.bin and gillespie_process.bin
            n_last (int, optional): Number of last reactions to consider. Defaults to None (all reactions).
            dump (bool, optional): Whether to save results to CSV. Defaults to False.
            
        Returns:
            np.ndarray: Array of effective rates per reaction type.
        """
        run_directory = Path(run_directory)

        timesteps_path = run_directory / 'gillespie_timesteps.bin'
        reactions_path = run_directory / 'gillespie_process.bin'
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
        
        if dump:
            eval_dir = run_directory / 'evaluations'
            if not eval_dir.exists():
                eval_dir.mkdir(exist_ok=True)
            with open(eval_dir / 'effective_rates.csv', 'w') as file:
                np.savetxt(
                    file,
                    effective_rates, delimiter=',', header='effective_rates', comments=''
                )
                _flush_file(file)
        
        return effective_rates

    @staticmethod
    def calculate_statistics(run_directory: Path, vis_polymer_min_length: int = 2, vis_monomer_min_length: int = 2, dump: bool = False):
        """Calculate statistics from polymer length file.

        Means and standard deviations are over frames. Missing capper or sequestered files give 0.
        With ``dump`` the result is written to ``evaluations/statistics.json``.
        
        Args:
            run_directory (Path): Directory containing gillespie_lengths.bin
            vis_polymer_min_length (int, optional): Minimum length for visible polymers. Defaults to 2.
            vis_monomer_min_length (int, optional): Minimum length for counting monomers. Defaults to 2.
            dump (bool, optional): Whether to save results to JSON. Defaults to False.
            
        Returns:
            dict: ``mean_polymer_count``, ``std_polymer_count`` (filaments per frame, including sequestered
                complexes), ``mean_length``, ``mean_vis_length`` (filaments of length ≥ ``vis_polymer_min_length``),
                ``mean_vis_monomers`` (total length of filaments ≥ ``vis_monomer_min_length`` per frame),
                ``mean_cappers``, ``std_cappers``, ``mean_sequestrated``, ``std_sequestrated``.
        """
        run_directory = Path(run_directory)

        length_file_path = run_directory / 'gillespie_lengths.bin'
        count_per_frame = CGCAnalysis.extract_polymer_counts(length_file_path)
        mean_polymer_count = np.mean(count_per_frame)
        std_polymer_count = np.std(count_per_frame)
        mean_vis_monomers = np.mean(CGCAnalysis.extract_monomers_per_frame(length_file_path, min_length=vis_monomer_min_length))
        mean_length = CGCAnalysis.extract_mean_length(length_file_path)
        mean_vis_length = CGCAnalysis.extract_mean_length(length_file_path, min_length=vis_polymer_min_length)

        capper_file_path = run_directory / 'gillespie_cappers.bin'
        mean_cappers = 0
        std_cappers = 0
        if capper_file_path.exists():
            mean_cappers = np.mean(CGCAnalysis.extract_cappers_per_frame(capper_file_path))
            std_cappers = np.std(CGCAnalysis.extract_cappers_per_frame(capper_file_path))

        sequestrated_file_path = run_directory / 'gillespie_sequestrated.bin'
        mean_sequestrated = 0
        std_sequestrated = 0
        if sequestrated_file_path.exists():
            mean_sequestrated = np.mean(CGCAnalysis.extract_sequestrated_per_frame(sequestrated_file_path))
            std_sequestrated = np.std(CGCAnalysis.extract_sequestrated_per_frame(sequestrated_file_path))

        results_dict = {
            'mean_polymer_count': mean_polymer_count,
            'std_polymer_count': std_polymer_count,
            'mean_length': mean_length,
            'mean_vis_monomers': mean_vis_monomers,
            'mean_vis_length': mean_vis_length,
            'mean_cappers': mean_cappers,
            'std_cappers': std_cappers,
            'mean_sequestrated': mean_sequestrated,
            'std_sequestrated': std_sequestrated
        }
        
        if dump:
            eval_dir = run_directory / 'evaluations'
            if not eval_dir.exists():
                eval_dir.mkdir(exist_ok=True)
            with open(eval_dir / 'statistics.json', 'w') as file:
                json.dump(results_dict, file, indent=4)
                _flush_file(file)

        return results_dict

    @staticmethod
    def calculate_mf_distributions(run_directory: Path, verbose: bool = False, dump: bool = False, echo_func=None):
        """Calculate polymer and length distributions.

        Histograms (density-normalised, unit-width bins centred on the integers) of the number of filaments per frame
        and of the filament lengths pooled over all frames. With ``dump`` they are written to
        ``evaluations/{polymer,length}_{hist,bin_edges}.csv``.
        
        Args:
            run_directory (Path): Directory containing gillespie_lengths.bin
            verbose (bool, optional): Whether to print verbose output. Defaults to False.
            dump (bool, optional): Whether to save results to CSV. Defaults to False.
            echo_func (callable, optional): Function to use for output. Defaults to print.
            
        Returns:
            tuple: (polymer_bin_edges, polymer_hist, length_bin_edges, length_hist)
        """
        if echo_func is None:
            echo_func = print
            
        run_directory = Path(run_directory)
        length_file_path = run_directory / 'gillespie_lengths.bin'
        extended_lengths = CGCAnalysis.load_length_file(length_file_path)
        count_per_frame = CGCAnalysis.extract_polymer_counts(length_file_path)

        if verbose:
            echo_func(f"Number of frames for length binning: {len(extended_lengths)}")
    
        flat_lengths = np.array(
            [polymer_length for polymers in extended_lengths for polymer_length in polymers]
        ).astype(int) # this flattens the list of list, since there is only one filament

        max_length = np.max(flat_lengths)

        polymer_bin_edges = np.arange(-0.5, max(count_per_frame)+0.5)
        polymer_hist, _ = np.histogram(count_per_frame, bins=polymer_bin_edges, density=True)

        length_bin_edges = np.arange(-0.5, max_length+0.5)
        length_hist, _ = np.histogram(flat_lengths, bins=length_bin_edges, density=True)

        if dump:
            eval_dir = run_directory / 'evaluations'
            if not eval_dir.exists():
                eval_dir.mkdir(exist_ok=True)
            with open(eval_dir / 'polymer_bin_edges.csv', 'w') as file:
                np.savetxt(
                    file,
                    polymer_bin_edges, delimiter=',', header='polymer_bin_edges', comments=''
                )
                _flush_file(file)
            with open(eval_dir / 'polymer_hist.csv', 'w') as file:
                np.savetxt(
                    file,
                    polymer_hist, delimiter=',', header='polymer_count_probability', comments=''
                )
                _flush_file(file)
            with open(eval_dir / 'length_bin_edges.csv', 'w') as file:
                np.savetxt(
                    file,
                    length_bin_edges, delimiter=',', header='length_bin_edges', comments=''
                )
                _flush_file(file)
            with open(eval_dir / 'length_hist.csv', 'w') as file:
                np.savetxt(
                    file,
                    length_hist, delimiter=',', header='length_probability', comments=''
                )
                _flush_file(file)

        return polymer_bin_edges, polymer_hist, length_bin_edges, length_hist

    @staticmethod
    def _evaluate_frap_file(
        fluorescence_mmap: np.memmap, fluorescence_times_mmap: np.memmap, frap_time: float, pre_frap_bins: int, verbose: bool = False, echo_func=None
    ):
        n_fraps: int = 0
        last_frap_time: float = 0.
        find_recovery_index: bool = False
        frap_times = []
        half_recovery_times = []
        for ii_value in range(fluorescence_mmap.shape[0]):
            time = fluorescence_times_mmap[ii_value]
            fluorescences = fluorescence_mmap[ii_value]

            if fluorescences == 0 and time - last_frap_time >= frap_time and not find_recovery_index: # frap event found
                pre_frap = np.mean(fluorescence_mmap[ii_value-pre_frap_bins:ii_value])
                n_fraps += 1
                last_frap_time = time
                find_recovery_index = True
            elif find_recovery_index:
                if fluorescences >= pre_frap/2.: # has recovered half the fluorescence
                    recovery_time = time - last_frap_time
                    half_recovery_times.append(float(recovery_time))
                    frap_times.append(float(last_frap_time))
                    find_recovery_index = False
            else:
                continue

        if verbose:
            echo_func(f"Found {n_fraps} FRAP events at {frap_times}")
            echo_func(f"Half recovery times: {half_recovery_times}")

        frap_times = np.asarray(frap_times)
        half_recovery_times = np.asarray(half_recovery_times)

        return frap_times, half_recovery_times


    @staticmethod
    def evaluate_frap(
        run_directory: Path, 
        frap_time: float | None = None, pre_frap_bins: int = 100, 
        verbose: bool = False, dump: bool = False, 
        echo_func=None
    ) -> dict[int, tuple[np.ndarray, np.ndarray]]:
        """Evaluate FRAP (Fluorescence Recovery After Photobleaching) events.

        A bleach is detected where the fluorescent count is 0 at least ``frap_time`` after the previous bleach. The
        half recovery time is the time until the count reaches half the mean of the ``pre_frap_bins`` entries before
        the bleach. Done for ``gillespie_frap.bin`` (limit 0) and every ``gillespie_frap_limit<L>.bin``; with ``dump``
        written to ``evaluations/half_recovery_times<L>.csv`` (no suffix for limit 0).
        
        Args:
            run_directory (Path): Directory containing FRAP binary files
            frap_time (float, optional): Time between FRAP events. Defaults to None (read from cgc_input.json).
            pre_frap_bins (int, optional): Number of bins before FRAP event to average. Defaults to 100.
            verbose (bool, optional): Whether to print verbose output. Defaults to False.
            dump (bool, optional): Whether to save results to CSV. Defaults to False.
            echo_func (callable, optional): Function to use for output. Defaults to print.
            
        Returns:
            dict[int, tuple[np.ndarray, np.ndarray]]: A dictionary mapping length limits to tuples of FRAP time points and half recovery times.
        """
        if echo_func is None:
            echo_func = print
            
        run_directory = Path(run_directory)

        if frap_time is None:
            parameters = json.load((run_directory / 'cgc_input.json').open('r'))
            if 'frap_time' not in parameters.keys():
                raise ValueError("frap_time not provided as argument and not found in parameters.")
        
            frap_time = parameters['frap_time']
            if verbose:
                echo_func(f"Using frap_time from parameters: {frap_time}")

        fluorescence_times_mmap = cgc_io.read_array(run_directory / "gillespie_frap_times.bin", mmap=True)

        all_frap_files = list(run_directory.glob("gillespie_frap*.bin"))
        if verbose:
            echo_func(f"Found {len(all_frap_files)} FRAP files.")
        
        results_dict = {}
        target_file_list = [run_directory / "gillespie_frap.bin"] + list(run_directory.glob("gillespie_frap_limit*.bin"))
        for target_frap_file in target_file_list:
            suffix = target_frap_file.stem.split("gillespie_frap_limit")[-1] if "gillespie_frap_limit" in target_frap_file.stem else ""

            fluorescence_mmap = cgc_io.read_array(target_frap_file, mmap=True)
            frap_times, half_recovery_times = CGCAnalysis._evaluate_frap_file(
                fluorescence_mmap, fluorescence_times_mmap, frap_time, pre_frap_bins, verbose=verbose, echo_func=echo_func
            )

            length_limit = int(suffix) if suffix else 0

            results_dict[length_limit] = (frap_times, half_recovery_times)

            if dump:
                eval_dir = run_directory / 'evaluations'
                if not eval_dir.exists():
                    eval_dir.mkdir(exist_ok=True)
                with open(eval_dir / f'half_recovery_times{suffix}.csv', 'w') as f:
                    np.savetxt(f,
                        np.column_stack((frap_times, half_recovery_times)), 
                        delimiter=',', header='frap_time,half_recovery_time', 
                        comments=''
                    )
                    _flush_file(f)

        return results_dict

    @staticmethod
    def _recovered_frap_window(
        run_directory: Path, frap_time: float, half_recovery_time: float, recovery_skip_half_times: float
    ) -> tuple[float, float, float]:
        """Time-weighted mean and std of gillespie_frap.bin after the last bleach, skipping the recovery.

        Bleaches happen at multiples of frap_time (they are not detected from zero fluorescence, because runs with
        almost no polymer often have zero fluorescence without a bleach). The window starts
        recovery_skip_half_times * half_recovery_time after the last bleach and ends with the simulation.

        Returns:
            tuple[float, float, float]: mean, std and length (in simulation time) of the window.
        """
        fluorescence_mmap = cgc_io.read_array(run_directory / "gillespie_frap.bin", mmap=True)
        times_mmap = cgc_io.read_array(run_directory / "gillespie_frap_times.bin", mmap=True)

        t_end = float(times_mmap[-1])
        last_bleach = np.ceil(t_end / frap_time - 1) * frap_time
        window_start = last_bleach + recovery_skip_half_times * half_recovery_time
        start_index = int(np.searchsorted(times_mmap, window_start))

        values = np.asarray(fluorescence_mmap[start_index:], dtype=np.float64)[:-1]
        weights = np.diff(np.asarray(times_mmap[start_index:], dtype=np.float64))
        if weights.size == 0 or weights.sum() <= 0:
            return float('nan'), float('nan'), 0.
        mean = np.average(values, weights=weights)
        std = np.sqrt(np.average((values - mean)**2, weights=weights))
        return float(mean), float(std), float(t_end - window_start)

    @staticmethod
    def calculate_temporal_spreads(
        run_directory: Path, min_length: int = 3, n_rate_blocks: int = 20, addition_reaction_index: int = 3,
        recovery_skip_half_times: float = 5., dump: bool = False
    ) -> dict:
        """Spread over time within a run: standard deviations of the steady-state fluctuations.

        These measure the size of the fluctuations, not the uncertainty of the means. Except for the fluorescence,
        all are taken over the second half of the simulation (frames, or blocks of simulation time).

        Args:
            run_directory (Path): Directory containing the cgc_filaments output files.
            min_length (int, optional): Minimum filament length for the length/count spreads. Defaults to 3.
            n_rate_blocks (int, optional): Number of time blocks the second half is split into for the spread of
                1/k_on^eff. Defaults to 20 (75 time units for sim_time = 3000).
            addition_reaction_index (int, optional): Index of the addition reaction in gillespie_process.bin
                (multi-filament runs: 3). Defaults to 3.
            recovery_skip_half_times (float, optional): FRAP window starts this many mean half recovery times after
                the last bleach (5: ~97 % recovered). Defaults to 5.
            dump (bool, optional): Whether to save results to evaluations/temporal_spreads.json. Defaults to False.

        Returns:
            dict: {
                "std_t_fluorescence", "mean_t_fluorescence", "t_window_fluorescence":
                    recovered FRAP fluorescence after the last bleach (time-weighted),
                "std_t_count<min_length>": number of filaments with L >= min_length per frame,
                "std_t_len<min_length>": sum of lengths >= min_length per filament and frame
                    (per-frame form of the histogram integral sum_{L >= min_length} p(L) L),
                "std_t_inv_addition_rate": 1/k_on^eff from blocks of simulation time,
                "std_t_cappers", "std_t_sequestrated", "std_t_capped": bound regulators per frame
                    (capped = cappers - sequestrated; 0 if the files are missing),
                "settings": the arguments above,
            }
        """
        run_directory = Path(run_directory)
        parameters = json.load((run_directory / 'cgc_input.json').open('r'))
        results = {}

        # fluorescence: recovered part of the FRAP signal after the last bleach
        if 'frap_time' in parameters and (run_directory / "gillespie_frap.bin").exists():
            hrt_path = run_directory / 'evaluations' / 'half_recovery_times.csv'
            if hrt_path.exists():
                half_recovery_times = np.loadtxt(hrt_path, delimiter=',', skiprows=1, ndmin=2)[:, 1]
            else:
                half_recovery_times = CGCAnalysis.evaluate_frap(run_directory)[0][1]
            mean, std, window = CGCAnalysis._recovered_frap_window(
                run_directory, parameters['frap_time'], float(np.mean(half_recovery_times)), recovery_skip_half_times
            )
            results.update(std_t_fluorescence=std, mean_t_fluorescence=mean, t_window_fluorescence=window)

        # filament counts and lengths per frame, second half
        frames = CGCAnalysis.load_length_file(run_directory / 'gillespie_lengths.bin')
        frames = frames[len(frames) // 2:]
        results[f'std_t_count{min_length}'] = float(np.std([np.sum(lengths >= min_length) for lengths in frames]))
        results[f'std_t_len{min_length}'] = float(np.std([
            np.sum(lengths[lengths >= min_length]) / max(len(lengths), 1) for lengths in frames
        ]))

        # 1/k_on^eff in blocks of simulation time, second half
        times = np.cumsum(CGCAnalysis.load_timestep_file(run_directory / 'gillespie_timesteps.bin').astype(np.float64))
        reactions = CGCAnalysis.load_process_file(run_directory / 'gillespie_process.bin')
        half = len(times) // 2
        block_edges = np.linspace(times[half], times[-1], n_rate_blocks + 1)
        addition_counts = np.histogram(times[half:][reactions[half:] == addition_reaction_index], bins=block_edges)[0]
        results['std_t_inv_addition_rate'] = float(np.std(np.diff(block_edges) / np.maximum(addition_counts, 1), ddof=1))

        # bound regulators per frame, second half
        counts = {}
        for name in ('cappers', 'sequestrated'):
            path = run_directory / f'gillespie_{name}.bin'
            if path.exists() and path.stat().st_size:
                per_frame = CGCAnalysis.extract_cappers_per_frame(path).astype(np.float64)
                counts[name] = per_frame[len(per_frame) // 2:]
        results['std_t_cappers'] = float(counts['cappers'].std()) if 'cappers' in counts else 0.
        results['std_t_sequestrated'] = float(counts['sequestrated'].std()) if 'sequestrated' in counts else 0.
        if 'cappers' in counts and 'sequestrated' in counts and len(counts['cappers']) == len(counts['sequestrated']):
            results['std_t_capped'] = float((counts['cappers'] - counts['sequestrated']).std())
        else:
            results['std_t_capped'] = results['std_t_cappers']

        results['settings'] = dict(
            min_length=min_length, n_rate_blocks=n_rate_blocks, addition_reaction_index=addition_reaction_index,
            recovery_skip_half_times=recovery_skip_half_times, window='second half (fluorescence: recovered after last bleach)',
        )

        if dump:
            eval_dir = run_directory / 'evaluations'
            eval_dir.mkdir(exist_ok=True)
            with open(eval_dir / 'temporal_spreads.json', 'w') as file:
                json.dump(results, file, indent=4)
                _flush_file(file)

        return results

class CGCAnalysisCLI:
    """Command-line interface for CGCAnalysis methods using Click."""
    
    @staticmethod
    @click.command()
    @click.option(
        'run_directory', '--run_directory', '-d',
        type=click.Path(exists=True, file_okay=False),
        help='Path to the directory containing the cgc_filaments output files.'
    )
    @click.option(
        'dump', '--dump/--no-dump', '-D',
        default=True,
        help='Dump results to a CSV file (default; --no-dump writes nothing).'
    )
    @click.option(
        'n_last', '--n_last', '-n',
        type=int,
        default=None,
        help='Number of last reactions to consider for effective rate calculation. If None, consider all reactions.'
    )
    def calculate_effective_rates(run_directory: str, n_last=None, dump: bool = False):
        """Calculate effective rates from gillespie simulation output."""
        click.echo('Found directory, loading data...')
        click.echo('Data loaded, calculating effective rates...')
        click.echo('opening reactions file')
        
        result = CGCAnalysis.calculate_effective_rates(Path(run_directory), n_last=n_last, dump=dump)
        
        click.echo('done')
        return result

    @staticmethod
    @click.command()
    @click.option(
        'run_directory', '--run_directory', '-d', 
        type=click.Path(exists=True, file_okay=False), 
        help='Path to the directory containing the cgc_filaments output files.'
    )
    @click.option(
        'vis_polymer_min_length', '--vis_polymer_min_length', '-vpm',
        type=int,
        default=2,
        help='Minimum length of polymer when visible.'
    )
    @click.option(
        'vis_monomer_min_length', '--vis_monomer_min_length', '-vmm',
        type=int,
        default=2,
        help='Minimum length of visible polymers for counting monomers.'
    )
    @click.option(
        'dump', '--dump/--no-dump', '-D',
        default=True,
        help='Dump results to a JSON file (default; --no-dump writes nothing).'
    )
    def calculate_statistics(run_directory: str, vis_polymer_min_length: int = 2, vis_monomer_min_length: int = 2, dump: bool = False):
        """Calculate statistics from polymer length file."""
        return CGCAnalysis.calculate_statistics(
            Path(run_directory), 
            vis_polymer_min_length=vis_polymer_min_length,
            vis_monomer_min_length=vis_monomer_min_length,
            dump=dump
        )

    @staticmethod
    @click.command()
    @click.option(
        'run_directory', '--run_directory', '-d', 
        type=click.Path(exists=True, file_okay=False), 
        help='Path to the directory containing the cgc_filaments output files.'
    )
    @click.option(
        'verbose', '--verbose', '-v',
        is_flag=True,
        help='Print verbose output.'
    )
    @click.option(
        'dump', '--dump/--no-dump', '-D',
        default=True,
        help='Dump results to CSV files (default; --no-dump writes nothing).'
    )
    def calculate_mf_distributions(run_directory: str, verbose: bool = False, dump: bool = False):
        """Calculate polymer and length distributions."""
        return CGCAnalysis.calculate_mf_distributions(
            Path(run_directory), 
            verbose=verbose,
            dump=dump,
            echo_func=click.echo
        )

    @staticmethod
    @click.command()
    @click.option(
        'run_directory', '--run_directory', '-d',
        type=click.Path(exists=True, file_okay=False),
        help='Path to the directory containing the cgc_filaments output files.'
    )
    @click.option(
        'verbose', '--verbose', '-v',
        is_flag=True,
        help='Print verbose output.'
    )
    @click.option(
        'pre_frap_bins', '--pre_frap_bins', '-b',
        type=click.INT,
        default=100,
        help='Number of bins to consider before each FRAP event.'
    )
    @click.option(
        'dump', '--dump/--no-dump', '-D',
        default=True,
        help='Dump results to CSV files (default; --no-dump writes nothing).'
    )
    def evaluate_frap(run_directory: str, frap_time: float | None = None, pre_frap_bins: int = 100, verbose: bool = False, dump: bool = True):
        """Evaluate FRAP (Fluorescence Recovery After Photobleaching) events."""
        return CGCAnalysis.evaluate_frap(
            Path(run_directory),
            frap_time=frap_time,
            pre_frap_bins=pre_frap_bins,
            verbose=verbose,
            dump=dump,
            echo_func=click.echo
        )

    @staticmethod
    @click.command()
    @click.option(
        'run_directory', '--run_directory', '-d',
        type=click.Path(exists=True, file_okay=False),
        help='Path to the directory containing the cgc_filaments output files.'
    )
    @click.option(
        'min_length', '--min_length', '-l',
        type=int, default=3,
        help='Minimum filament length for the length and count spreads.'
    )
    @click.option(
        'n_rate_blocks', '--n_rate_blocks', '-b',
        type=int, default=20,
        help='Number of time blocks of the second half used for the spread of 1/k_on^eff.'
    )
    @click.option(
        'recovery_skip_half_times', '--recovery_skip_half_times', '-s',
        type=float, default=5.,
        help='The FRAP window starts this many mean half recovery times after the last bleach.'
    )
    @click.option(
        'dump', '--dump/--no-dump', '-D',
        default=True,
        help='Dump results to evaluations/temporal_spreads.json (default; --no-dump writes nothing).'
    )
    def calculate_temporal_spreads(
        run_directory: str, min_length: int = 3, n_rate_blocks: int = 20, recovery_skip_half_times: float = 5.,
        dump: bool = True
    ):
        """Calculate the spread over time (steady-state fluctuations) of the evaluated quantities."""
        return CGCAnalysis.calculate_temporal_spreads(
            Path(run_directory), min_length=min_length, n_rate_blocks=n_rate_blocks,
            recovery_skip_half_times=recovery_skip_half_times, dump=dump
        )

class CGCAnalysisUtilities:
    """Helpers for analysis code that works on many evaluated runs."""
    @staticmethod
    def load_evaluations(results_dir, nlast_fluorescence: int = 50000, verbose: bool = True):
        """Read the evaluations of one run into a flat dict, plus the steady-state FRAP fluorescence.

        Needs ``statistics.json``, the four distribution CSVs and ``effective_rates.csv`` in ``evaluations/``;
        ``half_recovery_times*.csv`` and ``temporal_spreads.json`` are added if present. The mean and std of the
        fluorescence are taken over the last ``nlast_fluorescence`` entries of ``gillespie_frap.bin``, which must
        exist (and, for the means per length limit, of every ``gillespie_frap_limit<L>.bin``).

        Args:
            results_dir (Path): Run directory. Must be a ``Path``.
            nlast_fluorescence (int, optional): Entries at the end of the FRAP files used for the fluorescence.
                Defaults to 50000.
            verbose (bool, optional): Print the mean fluorescence of each length limit. Defaults to True.

        Returns:
            dict: The keys of ``statistics.json`` and ``temporal_spreads.json`` (without ``settings``);
                ``polymer_bin_edges``, ``polymer_hist``, ``length_bin_edges``, ``length_hist``, ``effective_rates``
                (arrays); ``frap_times<L>`` and ``half_recovery_times<L>`` per FRAP file; ``mean_fluorescence``,
                ``std_fluorescence`` and ``mean_fluorescence<L>``. Empty if ``evaluations/`` does not exist.
        """
        results = {}

        evaluations_path = Path(results_dir) / "evaluations"
        if not evaluations_path.exists():
            print(f"Evaluations directory not found in {results_dir}, skipping loading evaluations.")
            return results
        
        with open(evaluations_path / 'statistics.json', 'r') as f:
            statistics = json.load(f)
            results.update(statistics)
            f.close()
        
        mf_stats = ['polymer_bin_edges', 'polymer_hist', 'length_bin_edges', 'length_hist']
        for mf_stat in mf_stats:
            stat_path = evaluations_path / f"{mf_stat}.csv"
            results[mf_stat] = np.loadtxt(stat_path, skiprows=1, delimiter=',')
        
        effective_rates_path = evaluations_path / "effective_rates.csv"
        results['effective_rates'] = np.loadtxt(effective_rates_path, skiprows=1, delimiter=',')

        length_limits = []
        for hrt_file in evaluations_path.glob("half_recovery_times*.csv"):
            length_limit = hrt_file.stem.split("half_recovery_times")[-1]
            int_length = int(length_limit) if length_limit.isdigit() else 0
            length_limits.append(int_length)

            frap_results = np.loadtxt(hrt_file, delimiter=',', skiprows=1)
            results[f'frap_times{length_limit}'] = frap_results[:, 0]
            results[f'half_recovery_times{length_limit}'] = frap_results[:, 1]

        # spread over time (written by calculate-temporal-spreads), optional
        spreads_path = evaluations_path / "temporal_spreads.json"
        if spreads_path.exists():
            with open(spreads_path, 'r') as f:
                spreads = json.load(f)
            spreads.pop('settings', None)
            results.update(spreads)

        # load fluorescence data
        fluorescence_mmap = cgc_io.read_array(results_dir / "gillespie_frap.bin", mmap=True)
        results['mean_fluorescence'] = np.mean(fluorescence_mmap[-nlast_fluorescence:])
        results['std_fluorescence'] = np.std(fluorescence_mmap[-nlast_fluorescence:])
        for frap_file in (results_dir).glob("gillespie_frap_limit*.bin"):
            if "times" in frap_file.stem:
                continue
        
            length_limit = frap_file.stem.split("gillespie_frap_limit")[-1]
            int_length = int(length_limit) if length_limit.isdigit() else 0
            results[f'mean_fluorescence{length_limit}'] = np.mean(cgc_io.read_array(
                frap_file, mmap=True)[-nlast_fluorescence:]
            )
            if verbose:
                print(f"Loaded mean FRAP fluorescence for length limit {length_limit}: {results[f'mean_fluorescence{length_limit}']:.2e}")

        return results

@click.group()
def cli():
    """Evaluate cgcfilaments runs: each command reads one run directory (-d) and writes to <run>/evaluations/."""

cli.add_command(CGCAnalysisCLI.calculate_effective_rates)
cli.add_command(CGCAnalysisCLI.calculate_statistics)
cli.add_command(CGCAnalysisCLI.calculate_mf_distributions)
cli.add_command(CGCAnalysisCLI.evaluate_frap)
cli.add_command(CGCAnalysisCLI.calculate_temporal_spreads)