from pathlib import Path
import json
from itertools import product

from numpy import logspace, append, split
import pandas as pd
from bayes_opt import BayesianOptimization
from bayes_opt.util import load_logs

from capped_filaments.cgc_interface import MultiFilamentParameters

def load_optimized_params(target_dir: Path) -> pd.DataFrame:
    initial_params = MultiFilamentParameters(**json.load((target_dir / 'initial_params.json').open('r')))

    log_path = target_dir / 'optimisation_log.json'

    optimizer = BayesianOptimization(
        f=None,
        pbounds={
            'hydrolysis_rate': (-2, 2),
            'dissociation_rate': (-1, 3),
            'addition_rate': (0, 4),
            'poly_mono_fraction': (0, 3)
        },
        random_state=1234,
        # acquisition_function=acquisition_function
    )
    optimizer = load_logs(optimizer, logs=[str(log_path)])

    # read parameters
    optimal_addition_rate = 10**optimizer.max['params']['addition_rate']
    optimal_hydrolysis_rate = optimal_addition_rate * 10**optimizer.max['params']['hydrolysis_rate'] # 8.2/60. # from Mitchinson, converted to 1/s 
    optimal_dissociation_rate = optimal_addition_rate * 10**optimizer.max['params']['dissociation_rate']
    optimal_poly_mono_fraction = 10**optimizer.max['params']['poly_mono_fraction']

    optimal_params = {
        'hydrolysis_rate': optimal_hydrolysis_rate,
        'addition_rate': optimal_addition_rate,
        'dissociation_rate': optimal_dissociation_rate,
        'poly_mono_fraction': optimal_poly_mono_fraction,
    }

    return optimal_params

def main():
    optimisation_dir = Path(__file__).resolve().parent.parent / 'optimise_mf_experimental_multitarget'
    simulation_dir = Path(__file__).resolve().parent

    log_dir = simulation_dir / 'logs'
    if not log_dir.exists():
        log_dir.mkdir()

    # get these from bayesian optimisation runs
    optimal_params = load_optimized_params(optimisation_dir)
    
    monomer_reservoir = 5_000
    capper_fractions = logspace(-6, 0, 7, base=2)
    capper_fractions = append([0.], capper_fractions)
    capping_multipliers = logspace(-2, 2, 5, base=2)

    # took this from already performed runs with 0 cappers for target directory
    zero_capper_mean_length = 57.932

    for capper_fraction, capping_multiplier in product(capper_fractions, capping_multipliers):
        
        # this is still in units of addition rate and needs conversion
        addition_rate = optimal_params['addition_rate']
        hydrolysis_rate = optimal_params['hydrolysis_rate']
        dissociation_rate = optimal_params['dissociation_rate']
        poly_mono_fraction = optimal_params['poly_mono_fraction']
        n_cappers = int(round(capper_fraction*monomer_reservoir, 0))
        
        # rescale the splitting rate for two conditions:
        #   1: for the unperturbed system, r_split_eff = r_cap_eff
        #   but since r_split_eff is a monomer dependent rate and r_cap_eff is polymer dependent, we need to rescale
        #   so that r_cap * n_fil * n_mon_perfil = r_cap * n_fil
        #   2: as before, for n_cappers = n_monomers the capping / splitting rate should be r_on, therefore r_cap = r_on * capper_fraction
        splitting_rate = capper_fraction * addition_rate * capping_multiplier / zero_capper_mean_length
        
        mf_params = MultiFilamentParameters(
            hydrolysis_rate=float(hydrolysis_rate),
            addition_rate=float(addition_rate),
            dissociation_rate=float(dissociation_rate),
            capping_rate=0., # float(capper_fraction * addition_rate * capping_multiplier),
            monomer_reservoir=int(monomer_reservoir),
            poly_mono_fraction=float(poly_mono_fraction),
            capper_reservoir=int(n_cappers),
            sequestration_rate=0., # multiply by poly_mono_fraction to also sequester filaments in non-binding state
            splitting_rate=float(splitting_rate),
            sim_time=3_000, # [s] 10 hour experiment # 1e4/hydrolysis_rate,
            print_interval=1., # [s] print once per sec # (1/hydrolysis_rate)*10,
            monomer_lifetimes=True,
            fluorescence_limits=[3, 5, 10, 20]
        )
        mf_params.frap_time = mf_params.sim_time / 40.

        target_path = simulation_dir / f'nc_{n_cappers:d}_cmult_{capping_multiplier:.2e}'
        if not target_path.exists():
            target_path.mkdir()

        with open(target_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

        with open(target_path / 'extra_parameters.json', 'w') as f:
            extra_params = {
                'capper_fraction': capper_fraction,
                'capping_multiplier': capping_multiplier,
                'zero_capper_mean_length': zero_capper_mean_length
            }
            json.dump(extra_params, f, indent=4)

if __name__ == "__main__":
    main()