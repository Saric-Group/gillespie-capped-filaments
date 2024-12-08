from pathlib import Path
from dataclasses import asdict
import json

from numpy import logspace

from capped_filaments.cgc_interface import SingleFilamentParameters

def main():
    hydrolysis_rate = 1./13.25 # 1/s, rate of GTP hydrolysis
    addition_rate = hydrolysis_rate/0.08 # 1/s rate of GTP monomer attachment
    dissociation_rate = 2*addition_rate # 4.0e1*k_h # rate of GDP monomer detachment
    sim_time = 5e4/hydrolysis_rate # 5e5/k_h # as in SI

    capping_fractions = [0.] + logspace(-4, -1, 7, base=10).tolist()

    sf_params = SingleFilamentParameters(
        hydrolysis_rate=hydrolysis_rate,
        addition_rate=addition_rate,
        dissociation_rate=dissociation_rate,
        sim_time=sim_time,
        monomer_lifetimes=True
    )

    this_dir = Path(__file__).parent
    for capping_fraction in capping_fractions:
        sf_params.capping_rate = capping_fraction*addition_rate
        
        subdir_path = this_dir / f'cf_{capping_fraction:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(sf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()