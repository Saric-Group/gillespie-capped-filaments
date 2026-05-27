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
    poly_mono_fractions = np.logspace(-2, 4, 7)
    addition_rates = np.logspace(-2, 2, 9)
    
    monomer_reservoir = 5_000

    for addition_rate, poly_mono_fraction in product(addition_rates, poly_mono_fractions):

        # this is still in units of addition rate and needs conversion
        hydrolysis_rate = 8.2/60. # from mitchinson paper
        dissociation_rate = 6.5 # also this experimental assumption from erickson paper
        nucleation_rate = addition_rate
        
        mf_params = MultiFilamentParameters(
            hydrolysis_rate=float(hydrolysis_rate),
            addition_rate=float(addition_rate),
            dissociation_rate=float(dissociation_rate),
            nucleation_rate=float(nucleation_rate),
            monomer_reservoir=int(monomer_reservoir),
            poly_mono_fraction=float(poly_mono_fraction),
            sim_time=6_000, # [s] 10 hour experiment # 1e4/hydrolysis_rate,
            print_interval=1., # [s] print once per sec # (1/hydrolysis_rate)*10,
            monomer_lifetimes=True
        )
        mf_params.frap_time = mf_params.sim_time / 40.

        target_path = simulation_dir / f'ron_{addition_rate:.2e}_pmfrac_{poly_mono_fraction:.2e}'
        if not target_path.exists():
            target_path.mkdir()

        with open(target_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()