from pathlib import Path
import pickle
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from bayes_opt import acquisition, Events, BayesianOptimization, JSONLogger

from capped_filaments.cgc_interface import MultiFilamentParameters
from capped_filaments.optimize import CGCOptimizer, KBOptimizer

KHYD_SET = 8.2/60. # from Mitchinson, converted to 1/s

class CGCCost:
    def __init__(self, cgc_optimizer):
        self.cgc_optimizer = cgc_optimizer

    def __call__(self, *values, **kwargs):
        khyd = KHYD_SET/10**float(kwargs['addition_rate']) # constant in addition rate units
        return -self.cgc_optimizer.lifetime_kb(
            khyd,
            10**float(kwargs['dissociation_rate']), 
            10**float(kwargs['addition_rate']),
            5e0/khyd,
            1e4/khyd
        )

def backup_optimizer(event, instance):
    with open('cgc_optimizer.pkl', 'wb') as f:
        pickle.dump(instance, f)

def main():
    # get lifetime file from somehwere in notebooks
    lifetime_path = Path(__file__).resolve().parent.parent.parent / 'notebooks'  / 'experimental_data' / 'lifetime_probabilities_rad6.csv'
    lifetime_dist = pd.read_csv(lifetime_path)
    probabilities = lifetime_dist['count'].values
    lifetime_bin_centers = lifetime_dist['TRACK_DURATION'].values

    bin_selector = lifetime_bin_centers > 5
    probabilities = probabilities[bin_selector]
    lifetime_bin_centers = lifetime_bin_centers[bin_selector]

    lifetime_bins = lifetime_bin_centers - 0.25
    lifetime_bins = np.append(lifetime_bins, lifetime_bins[-1] + 1)

    probabilities /= np.trapezoid(probabilities, lifetime_bin_centers)
    experimental_target_bins = lifetime_bins # np.logspace(-3, 4, 300)
    experimental_target_bin_centers = 0.5 * (experimental_target_bins[1:] + experimental_target_bins[:-1])

    interp_experimental_target = np.interp(
        experimental_target_bin_centers,
        lifetime_bin_centers,
        probabilities,
        left=0.,
        right=0.
    )

    # load these from previously written file
    param_file_path = Path('initial_params.json')
    initial_params = MultiFilamentParameters(**json.load(param_file_path.open('r')))

    cgc_optimizer = KBOptimizer(
        initial_params=initial_params,
        target_distribution=probabilities,
        optimise_params=['hydrolysis_rate', 'dissociation_rate', 'addition_rate', 'print_interval', 'sim_time'],
        working_dir=Path("cgc_optimizer_run"),
        pad_mode='random',
        ka_units=True,
        n_lifetimes=50000
    )

    # write initial parameters to file
    with open(cgc_optimizer.working_dir / 'standard_cgc_input.json', 'w') as f:
        json.dump(cgc_optimizer.initial_params.to_dict(), f, indent=4)

    cgc_optimizer.set_target_distribution(experimental_target_bins, interp_experimental_target)

    cgc_cost = CGCCost(cgc_optimizer)
    acquisition_function = acquisition.UpperConfidenceBound(kappa=0.1)

    optimizer = BayesianOptimization(
        f=cgc_cost,
        pbounds={'dissociation_rate': (-2, 2), 'addition_rate': (-1, 2)},
        random_state=1234,
        acquisition_function=acquisition_function
    )

    optimizer.subscribe(
        event=Events.OPTIMIZATION_STEP,
        subscriber="Printer",
        callback=backup_optimizer,
    )

    json_logger = JSONLogger(path="optimisation_log.json")
    optimizer.subscribe(
        event=Events.OPTIMIZATION_STEP,
        subscriber=json_logger,
    )

    optimizer.maximize(init_points=30, n_iter=300)

if __name__ == "__main__":
    main()