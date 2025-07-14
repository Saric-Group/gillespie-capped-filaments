from pathlib import Path
import json
from itertools import product

from numpy import logspace, power, arange
from bayes_opt import BayesianOptimization
from bayes_opt.util import load_logs

from capped_filaments.cgc_interface import MultiFilamentParameters

def main():
    opti_dir = Path(__file__).resolve().parent.parent / 'optimise_mf_lifetimes_vhigh_nuc'
    optimizer = BayesianOptimization(
        f=None,
        pbounds={'hydrolysis_rate': (-1.5, 2), 'dissociation_rate': (-2, 2), 'addition_rate': (-2, 2)},
        random_state=1234
    )
    
    optimizer = load_logs(optimizer, logs=[str(opti_dir / 'optimisation_log.json')])
    addition_rate = 10**optimizer.max['params']['addition_rate']
    hydrolysis_rate = (10**optimizer.max['params']['hydrolysis_rate']) * addition_rate
    dissociation_rate = (10**optimizer.max['params']['dissociation_rate']) * addition_rate

    monomer_reservoir = 2000

    capper_fractions = logspace(-10, -3, 8, base=2)
    nucleation_rates = logspace(0, 4, 9).astype(float)*addition_rate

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
        n_cappers = int(capper_fraction*monomer_reservoir)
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