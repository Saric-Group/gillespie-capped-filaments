from pathlib import Path
from itertools import product
import json

from numpy import logspace, linspace

from capped_filaments.cgc_interface import SingleFilamentParameters

def main():
    # taken from the SI of chris' papera
    addition_rate = 8. # rate of GTP monomer attachment

    hydrolysis_rates = logspace(-2.5, 0, 6, base=10) * addition_rate
    dissociation_rates = linspace(1.1, 3, 6) * addition_rate

    sf_params = SingleFilamentParameters(
        hydrolysis_rate=10,
        addition_rate=addition_rate,
        dissociation_rate=10,
        sim_time=10,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    for hydrolysis_rate, dissociation_rate in product(hydrolysis_rates, dissociation_rates):
        sf_params.hydrolysis_rate = hydrolysis_rate
        sf_params.dissociation_rate = dissociation_rate
        sf_params.sim_time = 5e4 / hydrolysis_rate
        
        subdir_path = this_dir / f'hr_{hydrolysis_rate:.2e}_dr_{dissociation_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(sf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()