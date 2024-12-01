from pathlib import Path
from dataclasses import asdict
import json

from numpy import linspace

from capped_filaments.cgc_interface import SingleFilamentParameters

def main():
    addition_rate = 1. # rate of GTP monomer attachment
    dissociation_rate = 2. # 4.0e1*k_h # rate of GDP monomer detachment
    sim_time = 5e4 # 5e5/k_h # as in SI

    hydrolysis_rates = linspace(0.01, 1, 20)

    sf_params = SingleFilamentParameters(
        hydrolysis_rate=0.,
        addition_rate=addition_rate,
        dissociation_rate=dissociation_rate,
        sim_time=sim_time,
        monomer_lifetimes=False
    )

    this_dir = Path(__file__).parent
    for hydrolysis_rate in hydrolysis_rates:
        sf_params.hydrolysis_rate = hydrolysis_rate
        sf_params.sim_time = sim_time / hydrolysis_rate
        
        subdir_path = this_dir / f'hr_{hydrolysis_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(sf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()