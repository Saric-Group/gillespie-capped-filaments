from pathlib import Path
import json
from itertools import product

from numpy import logspace, power, arange, append, round

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    addition_rate = 1. # rate of GTP monomer attachment
    dissociation_rate = 5*addition_rate
    hydrolysis_rate = 1e-3*addition_rate
    monomer_reservoir = 2000

    capper_fractions = logspace(-6, 0, 7, base=2)
    capper_fractions = append([0.], capper_fractions)
    nucleation_rates = logspace(-4, 0, 9).astype(float)*addition_rate

    mf_params = MultiFilamentParameters(
        hydrolysis_rate=hydrolysis_rate,
        addition_rate=addition_rate,
        dissociation_rate=dissociation_rate,
        nucleation_rate=0.,
        capping_rate=0.,
        monomer_reservoir=monomer_reservoir,
        sim_time=1e5/hydrolysis_rate,
        print_interval=(1/hydrolysis_rate)*10,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    for (capper_fraction, nucleation_rate) in product(capper_fractions, nucleation_rates):
        n_cappers = int(round(capper_fraction*monomer_reservoir, 0))
        mf_params.capper_reservoir = int(n_cappers)
        mf_params.nucleation_rate = nucleation_rate
        mf_params.capping_rate = capper_fraction*addition_rate
        
        subdir_path = this_dir / f'nc_{n_cappers:d}_nr_{nucleation_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()