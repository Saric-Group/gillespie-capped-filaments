"""Parameter optimisation by running ``cgcfilaments`` in a loop.

``CGCOptimizer`` writes the current parameters as ``cgc_input.json`` into a working directory, runs the solver there
(``run_solver``) and reads observables from the output: the monomer lifetime distribution, the treadmilling speed and
the FRAP half recovery time. ``KBOptimizer`` scores the lifetime distribution against a target with the
Kullback-Leibler divergence; ``MultiTargetOptimizer`` adds the speed and FRAP targets. Their cost functions take the
optimised parameter values as positional arguments, so they can be passed to ``bayes_opt`` or ``SPSA``.

Every evaluation overwrites the output of the previous one in the working directory.
"""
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
    """Simultaneous Perturbation Stochastic Approximation (Spall): gradient descent with a two-point gradient estimate.

    Step k uses the gain a_k = a / (k + A)^alpha and the perturbation size c_k = c / k^gamma, with a random ±1
    perturbation in every dimension.
    """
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
        Args:
            a_numerator (float): a in a_k.
            a_denomiator_offset (float): A in a_k (stability constant).
            c_scale (float): c in c_k.
            dimension (int): Number of parameters.
            alpha (float, optional): Exponent of a_k. Defaults to 0.602.
            gamma (float, optional): Exponent of c_k. Defaults to 0.101.
            record_history (bool, optional): Append every step to ``history``; costs one extra function evaluation
                per step. Defaults to True.

        Indexing of k is 1-based; ``c_k(0)`` divides by zero.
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
        """Gain (step size) of the k-th iteration: a / (k + A)^alpha."""
        return self.a_numerator / ((k + self.a_denominator_offset) ** self.alpha)
    
    def c_k(self, k: int):
        """Perturbation size of the k-th iteration: c / k^gamma."""
        return self.c_scale / (k ** self.gamma)

    def delta_k(self, k: int):
        """
        Generate a random perturbation vector for the k-th iteration.
        The perturbation is a vector of +1 or -1 with equal probability, the bernoulli +- 1 distribution.
        """
        return 2 * np.round(self._rng.random(self.dimension)) - 1
    
    def step(self, fun: Callable):
        """One iteration: evaluate ``fun`` at theta ± c_k delta_k and move theta against the estimated gradient."""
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
        """Minimise ``fun`` with SPSA.

        Args:
            fun (Callable): Function to minimise, called as ``fun(*theta)``.
            max_iterations (int, optional): Number of iterations. Defaults to 1000.
            theta_zero (np.ndarray, optional): Start point; defaults to the current theta (zeros initially).
            reset (bool, optional): Restart at k = 0 and theta = 0 and clear the history. Defaults to False.

        Returns:
            np.ndarray: The final theta.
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
    """Treadmilling-speed target of ``MultiTargetOptimizer``: speed in nm/s and its weight ``lambda_`` in the cost."""
    target_speed: float
    lambda_: float = 1.0
    n_last: int | None = None

@dataclass
class FRAPParams:
    """FRAP target of ``MultiTargetOptimizer``: half recovery time in s, its weight, and ``evaluate_frap``'s ``pre_frap_bins``."""
    target_half_recovery_time: float
    lambda_: float = 1.0
    pre_frap_bins: int = 100

class CGCOptimizer:
    """Runs ``cgcfilaments`` for parameter sets that differ from ``initial_params`` in ``optimise_params``."""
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
        Args:
            initial_params: Parameters of every run; ``to_dict()`` is called once here, so they must be valid.
            target_distribution (np.ndarray): Target of the subclass' cost (``KBOptimizer`` sets it again with
                ``set_target_distribution``).
            optimise_params (list[str]): Field names of ``initial_params`` that the cost function's positional
                arguments replace, in that order.
            solver_path (Path, optional): The solver binary. Defaults to ``build/cgcfilaments`` in the checkout. It is
                only needed by ``run_solver``, so an optimizer that only reads an existing run works without a build.
            working_dir (Path, optional): Where the runs happen; created if missing. Defaults to
                ``./cgcfilaments_optimize``.
            log_file (Path, optional): Solver stdout and stderr of the last run. Defaults to
                ``<working_dir>/optimisation.log``.
            ka_units (bool, optional): Simulate in units of the addition rate: the solver gets ``addition_rate = 1``
                and times are divided by the requested ``addition_rate`` when read back. Defaults to False.

        Raises:
            ValueError: If an entry of ``optimise_params`` is not a field of ``initial_params``.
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

        if self.working_dir is None:
            self.working_dir = Path(os.getcwd()).resolve() / 'cgcfilaments_optimize'

        if self.log_file is None:
            self.log_file = self.working_dir.resolve() / 'optimisation.log'

        self.working_input_file = "cgc_input.json"

        if not self.working_dir.exists():
            print(f"No working directory found at {self.working_dir}, creating it.")
            self.working_dir.mkdir(exist_ok=True)
        
    def run_solver(self, *values):
        """Run the solver once with ``optimise_params`` set to ``values``.

        Writes ``cgc_input.json`` into ``working_dir`` (not validated) and waits for the solver. A failing solver is
        reported on stdout and not raised; the output files then belong to an incomplete run.

        Raises:
            FileNotFoundError: If the solver binary does not exist.
        """
        if not Path(self.solver_path).exists():
            raise FileNotFoundError(f"'cgcfilaments' binary not found at {self.solver_path}. Please build the project first.")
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
        """Density-normalised histogram of the monomer lifetimes of the last run.

        Args:
            bins (int | np.ndarray, optional): Passed to ``np.histogram``. Defaults to 100.
            n_last (int, optional): Use only the last ``n_last`` lifetimes. Defaults to None (all).

        Returns:
            tuple[np.ndarray, np.ndarray]: Histogram and bin edges (in s if ``ka_units``).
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
        """Treadmilling speed of the last run in nm/s.

        Effective on-rate k_on (1 - M / Ñ_FtsZ), with M the mean total filament length per frame (tip cappers
        included), times 5 nm per monomer. Needs a ``multi_filament`` run with ``monomer_reservoir``.

        Returns:
            float: Speed in nm/s.
        """
        
        parameters = MultiFilamentParameters(**self._current_param_dict)

        length_file_path = self.working_dir / "gillespie_lengths.bin"
        mean_vis_monomers = np.mean(CGCAnalysis.extract_monomers_per_frame(length_file_path))
        on_rate = self._current_ka if self.ka_units else parameters.addition_rate
        effective_on_rate = on_rate * (1 - mean_vis_monomers / parameters.monomer_reservoir)
        treadmilling_speed = effective_on_rate * 5 # effective on-rate in monomers/s, convert to nm/s by multiplying with 5 nm/monomer

        return treadmilling_speed
    
    def get_half_recovery_time(self, pre_frap_bins: int = 100):
        """Mean half recovery time of the last run (``CGCAnalysis.evaluate_frap``, all filaments).

        Returns ``2 * frap_time`` with a warning if no recovery was found.

        Raises:
            ValueError: If the parameters have no ``frap_time``.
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
    """Fits the monomer lifetime distribution: cost = Kullback-Leibler divergence D(target || simulated).

    Call ``set_target_distribution`` before the first cost evaluation; the cost function is ``lifetime_kb``.
    """
    def __init__(
        self,
        pad_mode: Union[str, float] = None,
        pad_width: float = 1e-6,
        n_lifetimes: int = None,
        *args,
        **kwargs
    ):
        """
        Args:
            pad_mode (str | float, optional): Value of the simulated distribution outside its range: None (0), a
                constant, or ``"random"`` (exponential noise of scale ``pad_width``, then renormalised).
            pad_width (float, optional): Scale of the ``"random"`` padding. Defaults to 1e-6.
            n_lifetimes (int, optional): Use only the last ``n_lifetimes`` lifetimes. Defaults to None (all).
            *args, **kwargs: Passed to ``CGCOptimizer``.
        """
        super().__init__(*args, **kwargs)

        self.pad_mode: Union[str, float] = pad_mode
        self.pad_width: float = pad_width
        self.n_lifetimes: int = n_lifetimes
        
    def set_target_distribution(self, target_bins: np.ndarray, target_distribution: np.ndarray):
        """Set the target lifetime histogram (bin edges and density) and clear the history."""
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
        """Cost function: run the solver with ``values`` and return the Kullback-Leibler divergence of the lifetimes.

        NaN bins (a run without lifetimes) are replaced by random values between 1e-6 and 1e-2; terms that are NaN
        (target density 0) count as 0. Each call is appended to ``history``.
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
    """Fits the lifetime distribution, the treadmilling speed and the FRAP half recovery time together.

    cost = ``kb_lambda`` · KL divergence + λ_speed · |ln(v_target / v)| + λ_FRAP · |ln(t_target / t_half)|; the speed
    and FRAP terms are only added after ``set_target_speed`` / ``set_target_half_recovery_time``. Needs
    ``MultiFilamentParameters`` with ``frap_time`` for the FRAP term.
    """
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
        """Add the treadmilling-speed term (target in nm/s). ``n_last`` is stored but not used by the cost."""
        self.speed_params = TreadmillingSpeedParams(target_speed=target_speed, lambda_=lambda_, n_last=n_last)

    def set_target_half_recovery_time(self, target_half_recovery_time: float, lambda_: float = 1.0, pre_frap_bins: int = 100):
        """Add the FRAP term (target half recovery time in s)."""
        self.frap_params = FRAPParams(target_half_recovery_time=target_half_recovery_time, lambda_=lambda_, pre_frap_bins=pre_frap_bins)

    def cost(self, *values):
        """Cost function: run the solver with ``values`` and return the weighted sum of all terms.

        Each call is printed and appended to ``history`` with the observables and the individual costs.
        """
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
