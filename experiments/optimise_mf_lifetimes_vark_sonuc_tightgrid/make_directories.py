import json
from pathlib import Path

import numpy as np

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    # poly_mono_fractions = [50, 500, 5000, 10_000, 20_000]
    poly_mono_fractions = np.logspace(0, 3, 10, base=10).astype(int).tolist()

    standard_params = MultiFilamentParameters(
        hydrolysis_rate=0.,
        addition_rate=0.,
        dissociation_rate=0.,
        capping_rate=0,
        sim_time=1e3,
        monomer_reservoir=2000,
        monomer_lifetimes = True,
        print_interval=100,
        nucleation_rate=1.0
    )

    logpath = Path(__file__).resolve().parent / 'logs'
    logpath.mkdir(parents=True, exist_ok=True)

    for poly_mono_fraction in poly_mono_fractions:
        standard_params.nucleation_rate = 1.
        standard_params.poly_mono_fraction = int(poly_mono_fraction)
        
        # Create directory for this nucleation rate
        dir_name = f'pmfrac_{poly_mono_fraction:.2e}'
        dir_path = Path(__file__).resolve().parent / dir_name
        dir_path.mkdir(parents=True, exist_ok=True)

        # Save parameters to a file in the directory
        params_file = dir_path / 'initial_params.json'
        with open(params_file, 'w') as f:
            json.dump(standard_params.to_dict(), f, indent=4)


if __name__ == '__main__':
    main()