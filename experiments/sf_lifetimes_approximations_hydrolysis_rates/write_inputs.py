from pathlib import Path
import json
from itertools import product

from numpy import logspace

from capped_filaments.cgc_interface import SingleFilamentParameters

def main():
    addition_rate = 1. # rate of GTP monomer attachment
    sim_time = 1e5 # 5e5/k_h # as in SI

    hydrolysis_rates = logspace(-2, 0, 20)
    dissociation_rates = [1.025, 2.] # 4.0e1*k_h # rate of GDP monomer detachment

    sf_params = SingleFilamentParameters(
        hydrolysis_rate=0.,
        addition_rate=addition_rate,
        dissociation_rate=1,
        sim_time=sim_time,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    for hydrolysis_rate, dissociation_rate in product(hydrolysis_rates, dissociation_rates):
        sf_params.hydrolysis_rate = hydrolysis_rate
        sf_params.sim_time = sim_time / hydrolysis_rate
        sf_params.dissociation_rate = dissociation_rate
        
        subdir_path = this_dir / f'hr_{hydrolysis_rate:.2e}_dr_{dissociation_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(sf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()