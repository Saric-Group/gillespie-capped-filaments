from pathlib import Path
import json

from numpy import linspace

from capped_filaments.cgc_interface import SingleFilamentParameters

def main():
    addition_rate = 1. # rate of GTP monomer attachment
    hydrolysis_rate = 0.01 * addition_rate # rate of GTP hydrolysis

    sim_time = 5e4/hydrolysis_rate # 5e5/k_h # as in SI

    dissociation_rates = linspace(1.09, 5.6, 20)
    
    sf_params = SingleFilamentParameters(
        hydrolysis_rate=hydrolysis_rate,
        addition_rate=addition_rate,
        dissociation_rate=1.,
        sim_time=sim_time,
        monomer_lifetimes=False
    )

    this_dir = Path(__file__).parent
    for dissociation_rate in dissociation_rates:
        sf_params.dissociation_rate = dissociation_rate

        subdir_path = this_dir / f'dr_{dissociation_rate:.2e}'
        if not subdir_path.exists():
            subdir_path.mkdir()

        with open(subdir_path / 'cgc_input.json', 'w') as f:
            json.dump(sf_params.to_dict(), f, indent=4)

if __name__ == '__main__':
    main()