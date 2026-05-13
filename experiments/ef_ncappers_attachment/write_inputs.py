from pathlib import Path
import json
from itertools import product

from numpy import logspace, power, arange, append

from capped_filaments.cgc_interface import EquilibriumFilamentParameters, MultiFilamentParameters

def main():
    simulation_dir = Path(__file__).parent
    log_dir = simulation_dir / 'logs'
    if not log_dir.exists():
        log_dir.mkdir()

    dissociation_rate = 1. # make dissociation rate time unit
    
    monomer_reservoir = 2000
    capper_fractions = logspace(-6, 0, 7, base=2)
    capper_fractions = append([0.], capper_fractions)

    addition_rates = logspace(0, 3, 7, base=10)

    mf_params = EquilibriumFilamentParameters(
        addition_rate=0.,
        dissociation_rate=dissociation_rate,
        wegner_multiplier=10.,
        poly_mono_fraction=5000,
        nucleation_rate=0.,
        capping_rate=0.,
        monomer_reservoir=monomer_reservoir,
        sim_time=1e5/dissociation_rate,
        print_interval=10/dissociation_rate,
        monomer_lifetimes=True,
        frap_time=1e4/dissociation_rate
    )

    this_dir = Path(__file__).parent
    for (capper_fraction, addition_rate) in product(capper_fractions, addition_rates):
        n_cappers = int(capper_fraction*monomer_reservoir)
        mf_params.capper_reservoir = int(n_cappers)
        mf_params.addition_rate = addition_rate
        mf_params.nucleation_rate = addition_rate
        mf_params.capping_rate = capper_fraction*addition_rate
        
        subdir_path = this_dir / f'nc_{n_cappers:d}_ar_{addition_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()