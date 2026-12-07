from pathlib import Path
import pickle
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from bayes_opt import acquisition, Events, BayesianOptimization, JSONLogger

from capped_filaments.cgc_interface import MultiFilamentParameters
from capped_filaments.optimize import MultiTargetOptimizer

class CGCCost:
    def __init__(self, cgc_optimizer):
        self.cgc_optimizer = cgc_optimizer

    def __call__(self, *values, **kwargs):
        return -self.cgc_optimizer.cost(
            10**float(kwargs['hydrolysis_rate']), 
            10**float(kwargs['dissociation_rate']), 
            10**float(kwargs['addition_rate']),
            10**float(kwargs['poly_mono_fraction']),
            1e3 * 10**float(kwargs['addition_rate']), # 1000s of sim time per addition rate unit
            1e0 * 10**float(kwargs['addition_rate']), # print every second
            1e2 * 10**float(kwargs['addition_rate']), # frap every 100s
        )

def backup_optimizer(event, instance):
    with open('cgc_optimizer.pkl', 'wb') as f:
        pickle.dump(instance, f)

def main():
    # lifetime targets from experimental_data/ in the repository root
    lifetime_path = Path(__file__).resolve().parent.parent.parent / 'experimental_data' / 'lifetime_probabilities_rad6.csv'
    lifetime_dist = pd.read_csv(lifetime_path)
    probabilities = lifetime_dist['count'].values
    lifetime_bin_centers = lifetime_dist['TRACK_DURATION'].values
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

    sim_time = 3000. # simulate for 3000s
    initial_params = MultiFilamentParameters(
            hydrolysis_rate=0.,
            addition_rate=0.,
            dissociation_rate=0.,
            sim_time=sim_time, # simulate for 1000s
            monomer_reservoir=3000,
            print_interval=sim_time/5000., # print 5000 frames
            poly_mono_fraction=1.,
            monomer_lifetimes=True,
            frap_time=sim_time/10.
        )

    cgc_optimizer = MultiTargetOptimizer(
        initial_params=initial_params,
        target_distribution=probabilities,
        optimise_params=[
            'hydrolysis_rate', 
            'dissociation_rate',
            'addition_rate',
            'poly_mono_fraction',
            'sim_time',
            'print_interval',
            'frap_time'
        ],
        working_dir=Path("cgc_optimizer_run"),
        pad_mode='random',
        ka_units=True, # work in real units now
        n_lifetimes=50000
    )

    # write initial parameters to file
    with open(cgc_optimizer.working_dir / 'standard_cgc_input.json', 'w') as f:
        json.dump(cgc_optimizer.initial_params.to_dict(), f, indent=4)

    with open('initial_params.json', 'w') as f:
        json.dump(initial_params.to_dict(), f, indent=4)

    # set targets for optimisation
    cgc_optimizer.set_target_distribution(experimental_target_bins, interp_experimental_target)
    cgc_optimizer.set_target_speed(35.34, n_last=50_000) # from dunajova et al.
    cgc_optimizer.set_target_half_recovery_time(5.00) # from dunajova et al.

    cgc_cost = CGCCost(cgc_optimizer)
    acquisition_function = acquisition.UpperConfidenceBound(kappa=0.1)

    optimizer = BayesianOptimization(
        f=cgc_cost,
        pbounds={
            'hydrolysis_rate': (-2, 2),
            'dissociation_rate': (-1, 3),
            'addition_rate': (0, 4),
            'poly_mono_fraction': (0, 3) # higher p/m fractions lead to no equilibration in reasonable timescale
        },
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

    with open('history.json', 'w') as f:
        json.dump(cgc_optimizer.history, f, indent=4)

if __name__ == "__main__":
    main()