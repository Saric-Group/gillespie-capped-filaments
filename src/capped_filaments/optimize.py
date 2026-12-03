from dataclasses import dataclass
import subprocess
import json
from pathlib import Path
from typing import Union, Callable
import os

import numpy as np
from scipy.integrate import simpson

from capped_filaments.cgc_interface import SingleFilamentParameters, MultiFilamentParameters, CGCAnalysis
from capped_filaments import io as cgc_io

class SPSA:
    def __init__(
        self,
        a_numerator: float,
        a_denomiator_offset: float,
        c_scale: float,
        dimension: int,
        alpha: float = 0.602,
        gamma: float = 0.101,
        record_history: bool = True
    ):
        """
        class for Simultaneous Perturbation Stochastic Approximation (SPSA).
        Indexing of k is 1-based, starting with 0 will break the program.
        """
        self.alpha: float = alpha
        self.a_numerator: float = a_numerator
        self.a_denominator_offset: float = a_denomiator_offset
        self.c_scale: float = c_scale
        self.gamma: float = gamma
        self.dimension: int = dimension

        self.record_history: bool = record_history
        self.history: list[dict] = []

        self._rng = np.random.default_rng()
        self._theta = np.zeros(self.dimension)
        self._k = 0

    def _set_optimal_exponents(self):
        self.alpha = 1.
        self.gamma = 1./6.

    def a_k(self, k: int):
        """
        Calculate the perturbation size for the k-th iteration.
        """
        return self.a_numerator / ((k + self.a_denominator_offset) ** self.alpha)
    
    def c_k(self, k: int):
        return self.c_scale / (k ** self.gamma)

    def delta_k(self, k: int):
        """
        Generate a random perturbation vector for the k-th iteration.
        The perturbation is a vector of +1 or -1 with equal probability, the bernoulli +- 1 distribution.
        """
        return 2 * np.round(self._rng.random(self.dimension)) - 1
    
    def step(self, fun: Callable):
        self._k += 1
        a_k = self.a_k(self._k)
        c_k = self.c_k(self._k)
        delta_k = self.delta_k(self._k)

        theta_plus = self._theta + (c_k * delta_k)
        theta_minus = self._theta - (c_k * delta_k)
        f_plus = fun(*theta_plus)
        f_minus = fun(*theta_minus)
        gradient = (f_plus - f_minus) / (2 * c_k * delta_k)

        if self.record_history:
            func_res = fun(*self._theta)
            self.history.append({
                'k': self._k - 1,
                'theta_plus': theta_plus,
                'theta_minus': theta_minus,
                'f_plus': f_plus,
                'f_minus': f_minus,
                'a_k': a_k,
                'c_k': c_k,
                'delta_k': delta_k,
                'theta': self._theta,
                'gradient': gradient,
                'fun': func_res,
            })

        self._theta -= a_k * gradient
    
    def optimize(
            self, 
            fun: Callable, 
            max_iterations: int = 1000,
            theta_zero: np.ndarray = None,
            reset: bool = False
        ):
        """
        Optimize the function using SPSA.
        :param fun: function to optimize, should take a vector of parameters as input.
        :param max_iterations: maximum number of iterations to run.
        """
        if reset:
            self._k = 0
            self._theta = np.zeros(self.dimension)
            if self.record_history:
                self.history.clear()

        if theta_zero is not None:
            if len(theta_zero) != self.dimension:
                raise ValueError(f"Length of theta_zero ({len(theta_zero)}) does not match the dimension ({self.dimension}).")
            self._theta = np.array(theta_zero, dtype=float)

        for _ in range(max_iterations):
            self.step(fun)
        
        return self._theta

@dataclass
class TreadmillingSpeedParams:
    target_speed: float
    lambda_: float = 1.0
    n_last: int | None = None

@dataclass
class FRAPParams:
    target_half_recovery_time: float
    lambda_: float = 1.0
    pre_frap_bins: int = 100

class CGCOptimizer:
    def __init__(
            self,
            initial_params: Union[SingleFilamentParameters, MultiFilamentParameters], 
            target_distribution: np.ndarray,
            optimise_params: list[str],
            solver_path: Path | None = None,
            working_dir: Path | None = None,
            log_file: Path | None = None,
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
        self.log_file = log_file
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

        if self.log_file is None:
            self.log_file = self.working_dir.resolve() / 'optimisation.log'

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
        
        logf = open(self.log_file, "w")
        try:
            res = subprocess.run(
                [str(self.solver_path), "-in", str(self.working_input_file)], 
                check=True, cwd=self.working_dir,
                stdout=logf,
                stderr=logf
            )
        except subprocess.CalledProcessError as e:
            print(f"Error running the solver: {e}")
            return
        finally:
            logf.close()

    def get_lifetime_distribution(self, bins=100, n_last: int=None):
        """
        Calculate the length distribution of polymers from the solver's output.
        """

        monomer_lifetimes = cgc_io.read_array(self.working_dir / "gillespie_monomer_lifetimes.bin")
        if n_last is not None:
            # use only the last n_last lifetimes
            monomer_lifetimes = monomer_lifetimes[-n_last:]
        if self.ka_units:
            # convert to seconds if system is in units of addition rate
            monomer_lifetimes /= self._current_ka

        lifetime_distribution, lifetime_bins_edges = np.histogram(monomer_lifetimes, bins=bins, density=True)

        return lifetime_distribution, lifetime_bins_edges

    def get_treadmilling_speed(self):
        """Extract the treadmilling speed in units of nm/s from the effective on-rate of the system

        Returns:
            _type_: _description_
        """
        
        parameters = MultiFilamentParameters(**self._current_param_dict)

        length_file_path = self.working_dir / "gillespie_lengths.bin"
        mean_vis_monomers = np.mean(CGCAnalysis.extract_monomers_per_frame(length_file_path))
        on_rate = self._current_ka if self.ka_units else parameters.addition_rate
        effective_on_rate = on_rate * (1 - mean_vis_monomers / parameters.monomer_reservoir)
        treadmilling_speed = effective_on_rate * 5 # effective on-rate in monomers/s, convert to nm/s by multiplying with 5 nm/monomer

        return treadmilling_speed
    
    def get_half_recovery_time(self, pre_frap_bins: int = 100):
        """Calculate the half recovery time from a FRAP experiment.
        """
        current_params = MultiFilamentParameters(**self._current_param_dict)

        if current_params.frap_time is None:
            raise ValueError("FRAP time must be provided in the parameters to calculate the half recovery time.")

        frap_times, half_recovery_times = CGCAnalysis.evaluate_frap(
            self.working_dir, frap_time=current_params.frap_time, 
            pre_frap_bins=pre_frap_bins, verbose=False, dump=False
        )[0]
        
        if len(half_recovery_times) == 0:
            print("WARNING: No half recovery times found, returning 2 * frap_time.")
            return 2 * current_params.frap_time

        half_recovery_times = np.array(half_recovery_times)
        
        # convert to seconds if system is in units of addition rate
        if self.ka_units:
            half_recovery_times /= self._current_ka

        return np.mean(half_recovery_times)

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

    def _lifetime_kb(self):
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

        return cost, simulated_bin_centers, lifetime_dist

    def lifetime_kb(self, *values):
        """
        Function to minimize. The function is the sum of squares of the difference
        between the target lifetime distribution and the simulated lifetime distribution.
        """
        self.run_solver(*values)

        cost, simulated_bin_centers, lifetime_dist = self._lifetime_kb()

        self.history.append({
            'bins': simulated_bin_centers,
            'lifetime_dist': lifetime_dist,
            'values': values,
            'cost': cost
        })

        return cost
    
class MultiTargetOptimizer(KBOptimizer):
    def __init__(
        self,
        *args,
        **kwargs
    ):
        super().__init__(*args, **kwargs)
        if not isinstance(self.initial_params, MultiFilamentParameters):
            raise ValueError("MultiTargetOptimizer requires MultiFilamentParameters as initial parameters.")

        self.speed_params: TreadmillingSpeedParams | None = None
        self.frap_params: FRAPParams | None = None
        self.kb_lambda: float = 1.0

    def set_target_speed(self, target_speed: float, lambda_: float = 1.0, n_last: int | None = None):
        self.speed_params = TreadmillingSpeedParams(target_speed=target_speed, lambda_=lambda_, n_last=n_last)

    def set_target_half_recovery_time(self, target_half_recovery_time: float, lambda_: float = 1.0, pre_frap_bins: int = 100):
        self.frap_params = FRAPParams(target_half_recovery_time=target_half_recovery_time, lambda_=lambda_, pre_frap_bins=pre_frap_bins)

    def cost(self, *values):
        self.run_solver(*values)

        cost = 0.0
        history_entry = {'values': values}

        speed = self.get_treadmilling_speed()
        if self.speed_params is not None:
            speed_cost = np.abs(speed - self.speed_params.target_speed)/self.speed_params.target_speed
            speed_cost = np.abs(np.log(self.speed_params.target_speed/speed))
            cost += speed_cost * self.speed_params.lambda_
        else:
            speed_cost = 0.
        
        history_entry['speed'] = float(speed)
        history_entry['speed_cost'] = float(speed_cost)

        if self.frap_params is not None:
            half_recovery_time = self.get_half_recovery_time(pre_frap_bins=self.frap_params.pre_frap_bins)
            frap_cost = np.abs(half_recovery_time - self.frap_params.target_half_recovery_time)/self.frap_params.target_half_recovery_time
            frap_cost = np.abs(np.log(self.frap_params.target_half_recovery_time/half_recovery_time))
            cost += frap_cost * self.frap_params.lambda_
        else:
            half_recovery_time = 0.
            frap_cost = 0.
        
        history_entry['half_recovery_time'] = float(half_recovery_time)
        history_entry['frap_cost'] = float(frap_cost)

        kb_cost, kb_bins, kb_lifetime_dist = self._lifetime_kb()
        cost += self.kb_lambda * kb_cost
        history_entry['kb_cost'] = float(kb_cost)
        history_entry['kb_bins'] = kb_bins.tolist()
        history_entry['kb_lifetime_dist'] = kb_lifetime_dist.tolist()

        history_entry['cost'] = float(cost)

        print(history_entry)
        self.history.append(history_entry)

        return cost
