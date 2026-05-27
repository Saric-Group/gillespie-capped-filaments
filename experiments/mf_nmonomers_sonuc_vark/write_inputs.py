from pathlib import Path
import json
from itertools import product

import numpy as np
from numpy import logspace, append
import pandas as pd
from bayes_opt import BayesianOptimization
from bayes_opt.util import load_logs

from capped_filaments.cgc_interface import MultiFilamentParameters

def load_optimized_params(target_dir: Path) -> pd.DataFrame:
    optimal_params_df = []
    for run_dir in target_dir.glob('pmfrac_*'): # edit if using multiple
        # get target k
        initial_params = MultiFilamentParameters(**json.load((run_dir / 'initial_params.json').open('r')))
        poly_mono_fraction = initial_params.poly_mono_fraction

        log_path = run_dir / 'optimisation_log.json'

        # make an optimiser to populate with log
        optimizer = BayesianOptimization(
            f=None,
            pbounds={'hydrolysis_rate': (-4, 4), 'dissociation_rate': (-4, 4), 'addition_rate': (-2, 2)},
            random_state=1234,
        )
        optimizer = load_logs(optimizer, logs=[str(log_path)])

        # read parameters
        addition_rate = 10**optimizer.max['params']['addition_rate'] # [s^-1]
        hydrolysis_rate = 10**optimizer.max['params']['hydrolysis_rate'] # [k_a]
        dissociation_rate = 10**optimizer.max['params']['dissociation_rate'] # [k_a]
        nucleation_rate = initial_params.nucleation_rate  # [k_a], should be 1.

        optimal_params_df.append({
            'hydrolysis_rate': hydrolysis_rate,
            'addition_rate': addition_rate,
            'dissociation_rate': dissociation_rate,
            'poly_mono_fraction': poly_mono_fraction,
            'nucleation_rate': nucleation_rate
        })

    optimal_params_df = pd.DataFrame(optimal_params_df)
    optimal_params_df.sort_values(by='poly_mono_fraction', inplace=True)

    return optimal_params_df

def main():
    optimisation_dir = Path(__file__).resolve().parent.parent / 'optimise_mf_lifetimes_vark_sonuc'
    simulation_dir = Path(__file__).resolve().parent

    log_dir = simulation_dir / 'logs'
    if not log_dir.exists():
        log_dir.mkdir()

    # get these from bayesian optimisation runs
    optimal_params_df = load_optimized_params(optimisation_dir)
    poly_mono_fractions = optimal_params_df['poly_mono_fraction'].unique()
    
    monomer_reservoir = 2000
    fit_concentration = 1.25 # microM, supposedly where lifetimes where measured
    target_concentrations = np.array([0.625, 0.9, 1.15, 1.25, 1.5, 2.0, 3.0, 5.0], dtype=float)
    concentration_multipliers = target_concentrations / fit_concentration

    for conc_mult, poly_mono_fraction in product(concentration_multipliers, poly_mono_fractions):
        optimal_params_entry = optimal_params_df[optimal_params_df['poly_mono_fraction'] == poly_mono_fraction]
        
        # this is still in units of addition rate and needs conversion
        addition_rate = optimal_params_entry['addition_rate'].values[0]
        hydrolysis_rate = optimal_params_entry['hydrolysis_rate'].values[0] * addition_rate
        dissociation_rate = optimal_params_entry['dissociation_rate'].values[0] * addition_rate
        nucleation_rate = optimal_params_entry['nucleation_rate'].values[0] * addition_rate # should be 1.

        # rescale according to concentration multiplier
        altered_addition_rate = conc_mult * addition_rate
        altered_nucleation_rate = conc_mult * nucleation_rate
        altered_reservoir = int(round(conc_mult * monomer_reservoir, 0))

        mf_params = MultiFilamentParameters(
            hydrolysis_rate=float(hydrolysis_rate),
            addition_rate=float(altered_addition_rate),
            dissociation_rate=float(dissociation_rate),
            capping_rate=0.,
            nucleation_rate=float(altered_nucleation_rate),
            monomer_reservoir=int(altered_reservoir),
            poly_mono_fraction=float(poly_mono_fraction),
            capper_reservoir=0,
            sequestration_rate=0., # multiply by poly_mono_fraction to also sequester filaments in non-binding state
            sim_time=3_000, # [s] 10 hour experiment # 1e4/hydrolysis_rate,
            print_interval=1., # [s] print once per sec # (1/hydrolysis_rate)*10,
            monomer_lifetimes=True
        )
        mf_params.frap_time = mf_params.sim_time / 40.

        target_path = simulation_dir / f'concmult_{conc_mult:.2e}_pmfrac_{poly_mono_fraction:.2e}'
        if not target_path.exists():
            target_path.mkdir()

        with open(target_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

        with open(target_path / 'extra_parameters.json', 'w') as f:
            extra_params = {
                'addition_rate': addition_rate,
                'nucleation_rate': nucleation_rate,
                'monomer_reservoir': monomer_reservoir,
                'concentration_multiplier': conc_mult,
                'concentration': np.round(conc_mult * fit_concentration, 2)
            }
            json.dump(extra_params, f, indent=4)

if __name__ == "__main__":
    main()