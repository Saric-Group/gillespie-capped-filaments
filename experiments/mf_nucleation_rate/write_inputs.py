from pathlib import Path
import json
from itertools import product

from numpy import logspace

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    addition_rate = 1. # rate of GTP monomer attachment
    hydrolysis_rate = 5.0e-2 # rate of GTP hydrolysis
    sim_time = 1e4/hydrolysis_rate # 5e5/k_h # as in SI
    monomer_reservoir = 2000

    nucleation_rates = logspace(-4, 0, 9).astype(float)*addition_rate
    dissociation_rates = logspace(0, 2, 5).astype(float)*addition_rate

    mf_params = MultiFilamentParameters(
        hydrolysis_rate=hydrolysis_rate,
        addition_rate=addition_rate,
        dissociation_rate=0,
        nucleation_rate=0.,
        monomer_reservoir=monomer_reservoir,
        sim_time=sim_time,
        print_interval=(1/hydrolysis_rate)*10,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    for (nucleation_rate, dissociation_rate) in product(nucleation_rates, dissociation_rates):
        mf_params.nucleation_rate = float(nucleation_rate)
        mf_params.dissociation_rate = float(dissociation_rate)
        mf_params.denucleation_rate = float(dissociation_rate)
        
        subdir_path = this_dir / f'nr_{nucleation_rate:.2e}_dr_{dissociation_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(mf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()