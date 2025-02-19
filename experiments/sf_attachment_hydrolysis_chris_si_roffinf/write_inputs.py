from pathlib import Path
from itertools import product
import json

from numpy import logspace, linspace, arange

from capped_filaments.cgc_interface import SingleFilamentParameters

def main():
    # taken from the SI of chris' paper, specifically the length heatmaps
    addition_rates = arange(1, 10, dtype=float) # s^-1 rate of GTP monomer attachment

    detachment_times = arange(2, 22, 2, dtype=float) # s, time it takes for hydrolysis, on average
    hydrolysis_rates = 1/detachment_times # s^-1, rate of GTP hydrolysis
    dissociation_rate = 1000. # s^-1 rate of GDP monomer detachment

    sf_params = SingleFilamentParameters(
        hydrolysis_rate=0,
        addition_rate=0,
        dissociation_rate=dissociation_rate,
        sim_time=0,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    this_dir.joinpath('logs').mkdir(exist_ok=True)
    for hydrolysis_rate, addition_rate in product(hydrolysis_rates, addition_rates):
        sf_params.hydrolysis_rate = hydrolysis_rate
        sf_params.addition_rate = addition_rate
        sf_params.sim_time = 5e4 / hydrolysis_rate
        
        subdir_path = this_dir / f'hr_{hydrolysis_rate:.2e}_ar_{addition_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(sf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()