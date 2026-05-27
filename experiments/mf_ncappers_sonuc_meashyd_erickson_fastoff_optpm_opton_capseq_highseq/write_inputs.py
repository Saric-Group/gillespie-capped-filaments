from pathlib import Path
import json
from itertools import product

from numpy import logspace, append
import pandas as pd
from bayes_opt import BayesianOptimization
from bayes_opt.util import load_logs

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    simulation_dir = Path(__file__).resolve().parent

    log_dir = simulation_dir / 'logs'
    if not log_dir.exists():
        log_dir.mkdir()

    # get these from bayesian optimisation runs
    with open(simulation_dir / 'optimal_params.json', 'r') as f:
        optimal_params: MultiFilamentParameters = MultiFilamentParameters(**json.load(f))

    optimal_params.sim_time = 6_000
    optimal_params.print_interval = 1.
    optimal_params.monomer_lifetimes = True
    optimal_params.frap_time = optimal_params.sim_time / 40.
    
    optimal_params.monomer_reservoir = 5_000
    capper_fractions = logspace(-6, 0, 7, base=2)
    capper_fractions = append([0.], capper_fractions)

    for capper_fraction in capper_fractions:
        n_cappers = int(round(capper_fraction*optimal_params.monomer_reservoir, 0))
        
        optimal_params.capper_reservoir = n_cappers
        optimal_params.capping_rate = capper_fraction * optimal_params.addition_rate
        optimal_params.sequestration_rate = capper_fraction * optimal_params.addition_rate * optimal_params.poly_mono_fraction

        target_path = simulation_dir / f'nc_{n_cappers:d}'
        if not target_path.exists():
            target_path.mkdir()

        with open(target_path / 'cgc_input.json', 'w') as f:
            json.dump(optimal_params.to_dict(), f, indent=4)

if __name__ == "__main__":
    main()