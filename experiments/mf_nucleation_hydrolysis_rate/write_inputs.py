from pathlib import Path
import json
from itertools import product

from numpy import logspace

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    addition_rate = 1. # rate of GTP monomer attachment
    dissociation_rate = 5*addition_rate
    monomer_reservoir = 2000

    nucleation_rates = logspace(-4, 0, 9).astype(float)*addition_rate
    hydrolysis_rates = logspace(-4, -1, 7).astype(float)*addition_rate

    mf_params = MultiFilamentParameters(
        hydrolysis_rate=0.,
        addition_rate=addition_rate,
        dissociation_rate=dissociation_rate,
        nucleation_rate=0.,
        monomer_reservoir=monomer_reservoir,
        sim_time=0.,
        print_interval=0.,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    for (nucleation_rate, hydrolysis_rate) in product(nucleation_rates, hydrolysis_rates):
        mf_params.nucleation_rate = float(nucleation_rate)
        mf_params.hydrolysis_rate = float(hydrolysis_rate)

        mf_params.sim_time = 1e4/hydrolysis_rate # 5e5/k_h # as in SI
        mf_params.print_interval = (1/hydrolysis_rate)*10
        
        subdir_path = this_dir / f'nr_{nucleation_rate:.2e}_hr_{hydrolysis_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()