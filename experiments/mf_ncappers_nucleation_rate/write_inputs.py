from pathlib import Path
import json
from itertools import product

from numpy import logspace, power, arange

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    addition_rate = 1. # rate of GTP monomer attachment
    dissociation_rate = 5*addition_rate
    hydrolysis_rate = 1e-3*addition_rate
    nucleation_rate = 1e-3*addition_rate
    capping_rate = addition_rate
    monomer_reservoir = 2000

    ns_cappers = (logspace(-3, -10, 8, base=2)*monomer_reservoir).astype(int)
    nucleation_rates = logspace(-4, -2, 5).astype(float)*addition_rate

    mf_params = MultiFilamentParameters(
        hydrolysis_rate=hydrolysis_rate,
        addition_rate=addition_rate,
        dissociation_rate=dissociation_rate,
        nucleation_rate=nucleation_rate,
        capping_rate=capping_rate,
        monomer_reservoir=monomer_reservoir,
        sim_time=1e4/hydrolysis_rate,
        print_interval=(1/hydrolysis_rate)*10,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    for (n_cappers, nucleation_rate) in product(ns_cappers, nucleation_rates):
        mf_params.capper_reservoir = int(n_cappers)
        mf_params.nucleation_rate = nucleation_rate
        
        subdir_path = this_dir / f'nc_{n_cappers:d}_nr_{nucleation_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()