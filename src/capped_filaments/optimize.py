import subprocess
import json
from pathlib import Path
from typing import Union
import os

import numpy as np

from capped_filaments.cgc_interface import SingleFilamentParameters, MultiFilamentParameters, CGCAnalysis

class CGCOptimizer:
    def __init__(
            self, 
            initial_params: Union[SingleFilamentParameters, MultiFilamentParameters], 
            target_distribution: np.ndarray, 
            optimise_params: list[str],
            solver_path: Path = None,
            working_dir: Path = None
        ):
        """
        Initialize the optimizer.
        """
        self.initial_params = initial_params
        self.target_distribution = target_distribution
        self.optimise_params = optimise_params
        self.solver_path = solver_path
        self.working_dir = working_dir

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
        param_dict = self.initial_params.to_dict()
        for param, value in zip(self.optimise_params, values):
            param_dict[param] = value

        # write the input file
        with open(self.working_dir/self.working_input_file, "w") as f:
            json.dump(param_dict, f, indent=4)
        
        try:
            res = subprocess.run(
                [str(self.solver_path), "-in", str(self.working_input_file)], 
                check=True, cwd=self.working_dir,
                stdout=subprocess.DEVNULL
            )
        except subprocess.CalledProcessError as e:
            print(f"Error running the solver: {e}")
            return


    def get_lifetime_distribution(self, bins=100):
        """
        Calculate the length distribution of polymers from the solver's output.
        """

        monomer_lifetimes = CGCAnalysis.load_timestep_file(self.working_dir / "gillespie_monomer_lifetimes.bin")
        lifetime_distribution, lifetime_bins_edges = np.histogram(monomer_lifetimes, bins=bins, density=True)

        return lifetime_distribution, lifetime_bins_edges
    
    @staticmethod
    def _bin_interpolation(x_interp, distribution, bin_edges):
        bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
        return np.interp(x_interp, bin_centers, distribution, left=0.1, right=0.1)