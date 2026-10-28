from dataclasses import dataclass, asdict
import json
import os
from pathlib import Path
import ctypes

import click
import numpy as np
import pandas as pd


def _flush_file(file_handle):
    file_handle.flush()
    os.fsync(file_handle.fileno())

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
    def load_capper_file(file_path: Path, step: int=1) -> list[list[int]]:
        return [
            frame for ii_frame, frame in enumerate(CGCAnalysis._get_frame_iterator(file_path)) if ((ii_frame%step) == 0)
        ]

    @staticmethod
    def load_sequestration_file(file_path: Path, step: int=1) -> list[list[int]]:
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
    def extract_cappers_per_frame(cappers_file_path: Path) -> np.ndarray[int]:
        return np.array([
            len(frame) for frame in CGCAnalysis._get_frame_iterator(cappers_file_path)
        ], dtype=np.int32)
    
    @staticmethod
    def extract_sequestrated_per_frame(sequestrated_file_path: Path) -> np.ndarray[int]:
        return np.array([
            len(frame) for frame in CGCAnalysis._get_frame_iterator(sequestrated_file_path)
        ], dtype=np.int32)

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
        timestep_file_name: str = 'gillespie_timesteps.bin'
    ):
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
        
        Args:
            run_directory (Path): Directory containing gillespie_lengths.bin
            vis_polymer_min_length (int, optional): Minimum length for visible polymers. Defaults to 2.
            vis_monomer_min_length (int, optional): Minimum length for counting monomers. Defaults to 2.
            dump (bool, optional): Whether to save results to JSON. Defaults to False.
            
        Returns:
            dict: Dictionary containing mean_polymer_count, std_polymer_count, mean_length, mean_vis_monomers, mean_vis_length.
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

        fluorescence_times_mmap = np.memmap(run_directory / "gillespie_frap_times.bin", mode='r', dtype=ctypes.c_longdouble)

        all_frap_files = list(run_directory.glob("gillespie_frap*.bin"))
        if verbose:
            echo_func(f"Found {len(all_frap_files)} FRAP files.")
        
        results_dict = {}
        target_file_list = [run_directory / "gillespie_frap.bin"] + list(run_directory.glob("gillespie_frap_limit*.bin"))
        for target_frap_file in target_file_list:
            suffix = target_frap_file.stem.split("gillespie_frap_limit")[-1] if "gillespie_frap_limit" in target_frap_file.stem else ""

            fluorescence_mmap = np.memmap(target_frap_file, mode='r', dtype=ctypes.c_uint32)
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
        'dump', '--dump', '-D',
        is_flag=True,
        default=True,
        help='Dump results to a CSV file.'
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
        'dump', '--dump', '-D',
        is_flag=True, default=True,
        help='Dump results to a JSON file.'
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
        'dump', '--dump', '-D',
        is_flag=True,
        default=True,
        help='Dump results to CSV files.'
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
        'dump', '--dump', '-D',
        is_flag=True,
        default=True,
        help='Dump results to CSV files.'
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

class CGCAnalysisUtilities:
    @staticmethod
    def load_evaluations(results_dir, nlast_fluorescence: int = 50000, verbose: bool = True):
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

        # load fluorescence data
        fluorescence_mmap = np.memmap(results_dir / "gillespie_frap.bin", mode='r', dtype=ctypes.c_uint32)
        results['mean_fluorescence'] = np.mean(fluorescence_mmap[-nlast_fluorescence:])
        results['std_fluorescence'] = np.std(fluorescence_mmap[-nlast_fluorescence:])
        for frap_file in (results_dir).glob("gillespie_frap_limit*.bin"):
            if "times" in frap_file.stem:
                continue
        
            length_limit = frap_file.stem.split("gillespie_frap_limit")[-1]
            int_length = int(length_limit) if length_limit.isdigit() else 0
            results[f'mean_fluorescence{length_limit}'] = np.mean(np.memmap(
                frap_file, mode='r', dtype=ctypes.c_uint32)[-nlast_fluorescence:]
            )
            if verbose:
                print(f"Loaded mean FRAP fluorescence for length limit {length_limit}: {results[f'mean_fluorescence{length_limit}']:.2e}")

        return results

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

@click.group()
def cli():
    """CGC Filaments CLI."""

cli.add_command(CGCAnalysisCLI.calculate_effective_rates)
cli.add_command(CGCAnalysisCLI.calculate_statistics)
cli.add_command(CGCAnalysisCLI.calculate_mf_distributions)
cli.add_command(CGCAnalysisCLI.evaluate_frap)