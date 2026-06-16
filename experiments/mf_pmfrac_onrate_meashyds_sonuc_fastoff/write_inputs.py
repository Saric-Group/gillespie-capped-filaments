from pathlib import Path
import json
from itertools import product

import numpy as np
from numpy import logspace, append
import pandas as pd

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    simulation_dir = Path(__file__).resolve().parent
    # get these from bayesian optimisation runs
    poly_mono_fractions = np.logspace(1, 4, 4)
    addition_rates = np.logspace(-3, 5, 9)
    hydrolysis_rates = [0.1367, 0.4, 4, 20] # mitchison paper, erickson paper, 10x erickson, 50x erickson
    
    monomer_reservoir = 5_000

    for addition_rate, poly_mono_fraction, hydrolysis_rate in product(addition_rates, poly_mono_fractions, hydrolysis_rates):
        nucleation_rate = addition_rate
        
        mf_params = MultiFilamentParameters(
            hydrolysis_rate=float(hydrolysis_rate),
            addition_rate=float(addition_rate),
            dissociation_rate=float(10 * addition_rate), # just detach from end quickly
            nucleation_rate=float(nucleation_rate),
            monomer_reservoir=int(monomer_reservoir),
            poly_mono_fraction=float(poly_mono_fraction),
            sim_time=1_000, # [s] 2 hour experiment
            print_interval=1., # [s] print once per sec
            monomer_lifetimes=True
        )
        mf_params.frap_time = mf_params.sim_time / 40.

        target_path = simulation_dir / f'ron_{addition_rate:.2e}_pmfrac_{poly_mono_fraction:.2e}_hr_{hydrolysis_rate:.2e}'
        if not target_path.exists():
            target_path.mkdir()

        with open(target_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()