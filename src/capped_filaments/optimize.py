import subprocess
import json
from pathlib import Path
from typing import Union
import os

import numpy as np
from scipy.integrate import simpson

from capped_filaments.cgc_interface import SingleFilamentParameters, MultiFilamentParameters, CGCAnalysis

class CGCOptimizer:
    def __init__(
            self, 
            initial_params: Union[SingleFilamentParameters, MultiFilamentParameters], 
            target_distribution: np.ndarray, 
            optimise_params: list[str],
            solver_path: Path = None,
            working_dir: Path = None,
            ka_units: bool = False
        ):
        """
        Initialize the optimizer.
        """
        self.initial_params = initial_params
        self.target_distribution = target_distribution
        self.optimise_params = optimise_params
        self.solver_path = solver_path
        self.working_dir = working_dir
        self.ka_units = ka_units

        self._current_param_dict: dict = self.initial_params.to_dict()
        self._current_ka = self.initial_params.addition_rate

        for param in self.optimise_params:
            if not hasattr(self.initial_params, param):
                raise ValueError(f"Parameter '{param}' is not a valid parameter for the given initial parameters of type {type(self.initial_params)}.")

        if self.solver_path is None:
            self.solver_path = Path(__file__).parent.parent.parent / "build" / "cgcfilaments"
        
        if not self.solver_path.exists():
            raise FileNotFoundError(f"'cgcfilaments' binary not found at {self.solver_path}. Please build the project first.")

        if self.working_dir is None:
            self.working_dir = Path(os.getcwd()).resolve() / 'cgcfilaments_optimize'

        self.working_input_file = "cgc_input.json"

        if not self.working_dir.exists():
            print(f"No working directory found at {self.working_dir}, creating it.")
            self.working_dir.mkdir(exist_ok=True)
        
    def run_solver(self, *values):
        """
        Run the cgcfilaments solver with the given input file.

        :param input_file: Path to the input JSON file.
        """
        self._current_param_dict = self.initial_params.to_dict()
        for param, value in zip(self.optimise_params, values):
            self._current_param_dict[param] = value

        if self.ka_units:
            self._current_ka = self._current_param_dict['addition_rate']
            self._current_param_dict['addition_rate'] = 1.

        # write the input file
        with open(self.working_dir/self.working_input_file, "w") as f:
            json.dump(self._current_param_dict, f, indent=4)
        
        try:
            res = subprocess.run(
                [str(self.solver_path), "-in", str(self.working_input_file)], 
                check=True, cwd=self.working_dir,
                stdout=subprocess.DEVNULL
            )
        except subprocess.CalledProcessError as e:
            print(f"Error running the solver: {e}")
            return


    def get_lifetime_distribution(self, bins=100, n_last: int=None):
        """
        Calculate the length distribution of polymers from the solver's output.
        """

        monomer_lifetimes = CGCAnalysis.load_timestep_file(self.working_dir / "gillespie_monomer_lifetimes.bin")
        if n_last is not None:
            # use only the last n_last lifetimes
            monomer_lifetimes = monomer_lifetimes[-n_last:]
        if self.ka_units:
            # convert to seconds if system is in units of addition rate
            monomer_lifetimes /= self._current_ka

        lifetime_distribution, lifetime_bins_edges = np.histogram(monomer_lifetimes, bins=bins, density=True)

        return lifetime_distribution, lifetime_bins_edges

class KBOptimizer(CGCOptimizer):
    def __init__(
        self,
        pad_mode: Union[str, float] = None,
        pad_width: float = 1e-6,
        n_lifetimes: int = None,
        *args,
        **kwargs
    ):
        super().__init__(*args, **kwargs)

        self.pad_mode: Union[str, float] = pad_mode
        self.pad_width: float = pad_width
        self.n_lifetimes: int = n_lifetimes
        
    def set_target_distribution(self, target_bins: np.ndarray, target_distribution: np.ndarray):
        self.target_bins = target_bins
        self.target_bin_centers = 0.5 * (target_bins[1:] + target_bins[:-1])
        self.target_distribution = target_distribution

        self.history: list[dict] = []

    def lifetime_kb(self, *values):
        """
        Function to minimize. The function is the sum of squares of the difference
        between the target lifetime distribution and the simulated lifetime distribution.
        """
        self.run_solver(*values)
        lifetime_dist, bin_edges = self.get_lifetime_distribution(bins=self.target_bins, n_last=self.n_lifetimes)
        
        where_nan = np.isnan(lifetime_dist)
        if np.any(where_nan):
            print(f"Nans in lifetime distribution, padding with random values.")
        lifetime_dist[where_nan] = np.pow(10, np.random.uniform(-2, -6, size=np.sum(where_nan)))

        simulated_bin_centers = 0.5 * (bin_edges[1:] + bin_edges[:-1])
        
        # lifetime_dist[lifetime_dist<1e-6] += 1e-6
        if self.pad_mode is None:
            interpolated_dist = np.interp(self.target_bin_centers, simulated_bin_centers, lifetime_dist, left=0.0, right=0.0)
        elif isinstance(self.pad_mode, float):
            # pad the distribution with a constant value
            interpolated_dist = np.interp(self.target_bin_centers, simulated_bin_centers, lifetime_dist, left=self.pad_mode, right=self.pad_mode)
        elif self.pad_mode == 'random':
            interpolated_dist = np.interp(self.target_bin_centers, simulated_bin_centers, lifetime_dist, left=0, right=0)
            interpolated_dist += np.random.exponential(self.pad_width, size=interpolated_dist.shape)
            interpolated_dist /= np.trapezoid(interpolated_dist, self.target_bin_centers)
        elif self.pad_mode == 'exp':
            # TODO: make some exponential decay from center?
            raise NotImplementedError("Exponential padding is not implemented yet.")

        # use kullback-leibler divergence
        # where_large_enough = np.logical_and(interpolated_dist > 1e-10, self.target_distribution > 1e-10)
        kb_divergence = self.target_distribution * np.log(self.target_distribution / interpolated_dist)
        kb_divergence[np.isnan(kb_divergence)] = 0.0
        cost = np.trapezoid(kb_divergence, self.target_bin_centers)

        self.history.append({
            'bins': simulated_bin_centers,
            'lifetime_dist': lifetime_dist,
            'values': values,
            'cost': cost
        })

        return cost