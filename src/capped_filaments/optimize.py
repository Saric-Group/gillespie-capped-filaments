import subprocess
import json
from pathlib import Path
import numpy as np
from capped_filaments.cgc_interface import MultiFilamentParameters, CGCAnalysis

class CGCOptimizer:
    def __init__(self, solver_path: Path, target_distribution: np.ndarray, output_dir: Path, max_steps: int = 1000):
        """
        Initialize the optimizer.

        :param solver_path: Path to the compiled cgcfilaments binary.
        :param target_distribution: The target length distribution to optimize against.
        :param output_dir: Directory where the solver will write its output files.
        :param max_steps: Maximum number of simulation steps to run.
        """
        self.solver_path = solver_path
        self.target_distribution = target_distribution
        self.output_dir = output_dir
        self.max_steps = max_steps

    def prepare_input(self, params: MultiFilamentParameters, input_file: Path):
        """
        Prepare the input JSON file for the solver.

        :param params: MultiFilamentParameters object containing simulation parameters.
        :param input_file: Path to save the input JSON file.
        """
        with open(input_file, "w") as f:
            json.dump(params.to_dict(), f, indent=4)

    def run_solver(self, input_file: Path):
        """
        Run the cgcfilaments solver with the given input file.

        :param input_file: Path to the input JSON file.
        """
        subprocess.run([self.solver_path, "-in", str(input_file)], check=True)

    def calculate_length_distribution(self, length_file: Path):
        """
        Calculate the length distribution of polymers from the solver's output.

        :param length_file: Path to the binary file containing polymer lengths.
        :return: A numpy array representing the length distribution.
        """
        polymer_lengths = CGCAnalysis.load_length_file(length_file)
        all_lengths = [length for frame in polymer_lengths for length in frame]
        max_length = max(all_lengths) if all_lengths else 0
        distribution = np.zeros(max_length + 1, dtype=int)
        for length in all_lengths:
            distribution[length] += 1
        return distribution / np.sum(distribution) if np.sum(distribution) > 0 else distribution

    def cost_function(self, distribution):
        """
        Compute the cost function as the difference between the target and current distributions.

        :param distribution: The current length distribution.
        :return: A float representing the cost.
        """
        return np.sum((self.target_distribution - distribution) ** 2)

    def optimize(self, params: MultiFilamentParameters):
        """
        Run the optimization process.

        :param params: MultiFilamentParameters object containing simulation parameters.
        :return: The cost value and the final length distribution.
        """
        # Prepare input file
        input_file = self.output_dir / "cgc_input.json"
        self.prepare_input(params, input_file)

        # Run the solver
        self.run_solver(input_file)

        # Analyze output
        length_file = self.output_dir / "gillespie_lengths.bin"
        length_distribution = self.calculate_length_distribution(length_file)

        # Compute cost
        cost = self.cost_function(length_distribution)
        return cost, length_distribution