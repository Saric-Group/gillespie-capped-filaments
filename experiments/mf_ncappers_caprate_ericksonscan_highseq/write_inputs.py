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
    

    addition_rate = 100
    hydrolysis_rate = 0.4
    dissociation_rate = 6.5
    poly_mono_fraction = 1000

    monomer_reservoir = 5_000
    capper_fractions = logspace(-6, 0, 7, base=2)
    capper_fractions = append([0.], capper_fractions)
    capping_multipliers = logspace(-2, 2, 5, base=2)

    for capper_fraction, capping_multiplier in product(capper_fractions, capping_multipliers):
        n_cappers = int(round(capper_fraction*monomer_reservoir, 0))
        
        mf_params = MultiFilamentParameters(
            hydrolysis_rate=float(hydrolysis_rate),
            addition_rate=float(addition_rate),
            dissociation_rate=float(dissociation_rate),
            capping_rate=0., # float(capper_fraction * addition_rate * capping_multiplier),
            monomer_reservoir=int(monomer_reservoir),
            poly_mono_fraction=float(poly_mono_fraction),
            capper_reservoir=int(n_cappers),
            sequestration_rate=float(capper_fraction * addition_rate * capping_multiplier * poly_mono_fraction), # multiply by poly_mono_fraction to also sequester filaments in non-binding state
            sim_time=3_000, # [s] 10 hour experiment # 1e4/hydrolysis_rate,
            print_interval=1., # [s] print once per sec # (1/hydrolysis_rate)*10,
            monomer_lifetimes=True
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
            }
            json.dump(extra_params, f, indent=4)

if __name__ == "__main__":
    main()