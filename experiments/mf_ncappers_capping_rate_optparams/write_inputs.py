from pathlib import Path
import json
from itertools import product

from numpy import logspace, append
import pandas as pd
from bayes_opt import BayesianOptimization
from bayes_opt.util import load_logs

from capped_filaments.cgc_interface import MultiFilamentParameters

def load_optimized_params(target_dir: Path) -> pd.DataFrame:
    optimal_params_df = []
    for run_dir in target_dir.glob('nucleation_rate_*'):
        # get target nucleation rate
        initial_params = MultiFilamentParameters(**json.load((run_dir / 'initial_params.json').open('r')))
        nucleation_rate = initial_params.nucleation_rate

        log_path = run_dir / 'optimisation_log.json'

        # make an optimiser to populate with log
        optimizer = BayesianOptimization(
            f=None,
            pbounds={'hydrolysis_rate': (-1.5, 2), 'dissociation_rate': (-2, 2), 'addition_rate': (-2, 2)},
            random_state=1234,
        )
        optimizer = load_logs(optimizer, logs=[str(log_path)])

        # read parameters
        addition_rate = 10**optimizer.max['params']['addition_rate'] # [s^-1]
        hydrolysis_rate = 10**optimizer.max['params']['hydrolysis_rate'] # [k_a]
        dissociation_rate = 10**optimizer.max['params']['dissociation_rate'] # [k_a]

        optimal_params_df.append({
            'nucleation_rate': nucleation_rate,
            'hydrolysis_rate': hydrolysis_rate,
            'addition_rate': addition_rate,
            'dissociation_rate': dissociation_rate,
        })

    optimal_params_df = pd.DataFrame(optimal_params_df)
    optimal_params_df.sort_values(by='nucleation_rate', inplace=True)

    return optimal_params_df

def main():
    optimisation_dir = Path(__file__).resolve().parent.parent / 'optimise_mf_lifetimes_varnuc'
    simulation_dir = Path(__file__).resolve().parent

    # get these from bayesian optimisation runs
    optimal_params_df = load_optimized_params(optimisation_dir)
    nucleation_rates = optimal_params_df['nucleation_rate'].unique()
    nucleation_rates = [sorted(nucleation_rates)[3]]
    capping_multipliers = logspace(-2, 2, 5, base=2)
    
    monomer_reservoir = 2000
    capper_fractions = logspace(-6, 0, 7, base=2)
    capper_fractions = append([0.], capper_fractions)

    for capper_fraction, nucleation_rate, capping_multiplier in product(capper_fractions, nucleation_rates, capping_multipliers):
        optimal_params_entry = optimal_params_df[optimal_params_df['nucleation_rate'] == nucleation_rate]
        
        # this is still in units of addition rate and needs conversion
        addition_rate = optimal_params_entry['addition_rate'].values[0]
        hydrolysis_rate = optimal_params_entry['hydrolysis_rate'].values[0] * addition_rate
        dissociation_rate = optimal_params_entry['dissociation_rate'].values[0] * addition_rate
        n_cappers = int(round(capper_fraction*monomer_reservoir, 0))
        
        mf_params = MultiFilamentParameters(
            hydrolysis_rate=hydrolysis_rate,
            addition_rate=addition_rate,
            dissociation_rate=dissociation_rate,
            capping_rate=capper_fraction * addition_rate * capping_multiplier,
            nucleation_rate=nucleation_rate * addition_rate,
            monomer_reservoir=monomer_reservoir,
            capper_reservoir=n_cappers,
            sim_time=5e5/hydrolysis_rate,
            print_interval=(1/hydrolysis_rate)*10,
            monomer_lifetimes=True,
            frap_time=2.5e5/hydrolysis_rate,
        )

        target_path = simulation_dir / f'nc_{n_cappers:d}_nr_{nucleation_rate:.2e}_cm_{capping_multiplier:.2e}'
        if not target_path.exists():
            target_path.mkdir()

        with open(target_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == "__main__":
    main()