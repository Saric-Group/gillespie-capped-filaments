"""Panels of SI figure ``sifig_optimisation`` (Bayesian optimisation of the treadmilling parameters), from ``optimise_params.ipynb``.

Transcribes the notebook sections "Experimental Data", "Multi-Parameter Optimisation" and "Visualisation of optimisation":

    a  comparison of best fit to experimental observables -> optimise_params_experimental_multitarget.pdf
    b  filament number / length distributions             -> optimise_params_experimental_multitarget_distributions.pdf
    c  PCA of the optimisation history                    -> optimise_params_experimental_multitarget_pca.pdf

It also prints the optimal parameters (SI table ``tab:optimised_params``).

Panels a and b need a simulation with the optimal parameters (3000 s of simulated time). By default the deposited run
``experiments/optimise_mf_experimental_multitarget/optimum`` (part of the published data) is re-used; without it the script
uses ``notebooks/cgc_optimizer_run`` and runs ``cgcfilaments`` there if that directory holds no run with exactly these
parameters (as in the notebook). ``--rerun`` always simulates again, in ``notebooks/cgc_optimizer_run`` unless
``--run-dir`` is given, so the deposited run is never overwritten.

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/plot_sifig_optimisation.py                  # writes to figures/sifig_optimisation/
    python notebooks/plot_sifig_optimisation.py --rerun          # force a new simulation
    python notebooks/plot_sifig_optimisation.py --no-prettyfig   # plain matplotlib, no LaTeX

Data: ``experiments/optimise_mf_experimental_multitarget/{optimisation_log.json,history.json}`` and
``experimental_data/lifetime_probabilities_rad6.csv``.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plotting_utils as bs_putils

# the figure style (prettyfig or plain matplotlib) has to be activated before matplotlib.pyplot is imported
_parser = bs_putils.FigureStyle.script_argparser(__doc__.split("\n")[0], outdir=bs_putils.Paths.FIGURES_DIR / "sifig_optimisation")
_parser.add_argument("--run-dir", type=Path, default=None,
                     help="working directory of the simulation with the optimal parameters (default: the deposited run "
                          "experiments/optimise_mf_experimental_multitarget/optimum if present, else notebooks/cgc_optimizer_run)")
_parser.add_argument("--rerun", action="store_true", help="simulate again even if --run-dir holds a matching run")
ARGS = bs_putils.FigureStyle.parse_script_args(_parser)

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd
from bayes_opt import acquisition, BayesianOptimization
from bayes_opt.util import load_logs
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from capped_filaments.cgc_interface import MultiFilamentParameters, CGCAnalysis
from capped_filaments.optimize import MultiTargetOptimizer

# ======================================================================================================
# Figure setup (as in optimise_params.ipynb)
# ======================================================================================================
fontsize = bs_putils.SI_LAYOUT.apply().fontsize
page_width = bs_putils.SI_LAYOUT.page_width
linewidth = bs_putils.SI_LAYOUT.linewidth

optimisation_dir = bs_putils.Paths.EXPERIMENTS_DIR / 'optimise_mf_experimental_multitarget'
deposited_run_dir = optimisation_dir / 'optimum'  # the run of the optimum in the published data
if ARGS.run_dir is None:
    deposited = (deposited_run_dir / 'gillespie_monomer_lifetimes.bin').exists()
    ARGS.run_dir = deposited_run_dir if deposited and not ARGS.rerun else bs_putils.Paths.NOTEBOOK_DIR / 'cgc_optimizer_run'
optimised_params = ['hydrolysis_rate', 'dissociation_rate', 'addition_rate', 'poly_mono_fraction']


def load_experimental_lifetimes():
    """optimise_params.ipynb "Experimental Data": monomer lifetime distribution on its bins."""
    lifetime_bin_centers, probabilities, lifetime_bins = bs_putils.ExperimentLoaders.load_lifetime_distribution()
    probabilities /= np.trapezoid(probabilities, lifetime_bin_centers)
    target_bins = lifetime_bins
    target_bin_centers = 0.5 * (target_bins[1:] + target_bins[:-1])
    interp_target = np.interp(target_bin_centers, lifetime_bin_centers, probabilities, left=0., right=0.)
    return probabilities, target_bins, target_bin_centers, interp_target


def load_optimal_parameters() -> dict:
    """optimise_params.ipynb "Multi-Parameter Optimisation": best point of the Bayesian optimisation log."""
    optimizer = BayesianOptimization(
        f=None,
        pbounds={
            'hydrolysis_rate': (-2, 2),
            'dissociation_rate': (-1, 3),
            'addition_rate': (0, 4),
            'poly_mono_fraction': (0, 4)
        },
        random_state=1234,
        acquisition_function=acquisition.UpperConfidenceBound(kappa=0.1),
    )
    optimizer = load_logs(optimizer, logs=[str(optimisation_dir / 'optimisation_log.json')])

    best = optimizer.max['params']
    addition_rate = 10**best['addition_rate']
    optimal = {
        'hydrolysis_rate': addition_rate * 10**best['hydrolysis_rate'],
        'dissociation_rate': addition_rate * 10**best['dissociation_rate'],
        'addition_rate': addition_rate,
        'poly_mono_fraction': 10**best['poly_mono_fraction'],
    }
    print(f"Found a set of optimal parameters (error {optimizer.max['target']:.2e}), SI table tab:optimised_params:")
    print(f"  k_on = {optimal['addition_rate']:.3g} 1/s, k_off = {optimal['dissociation_rate']:.3g} 1/s, "
          f"k_hyd = {optimal['hydrolysis_rate']:.3g} 1/s, K_nuc = {optimal['poly_mono_fraction']:.3g}")
    return optimal


def evaluate_optimum(optimal: dict, probabilities, target_bins, interp_target) -> tuple[MultiTargetOptimizer, dict]:
    """Run (or re-use) a simulation at the optimum and evaluate the optimisation targets."""
    run_params = MultiFilamentParameters(
        hydrolysis_rate=optimal['hydrolysis_rate'],
        addition_rate=optimal['addition_rate'],
        dissociation_rate=optimal['dissociation_rate'],
        poly_mono_fraction=optimal['poly_mono_fraction'],
        capping_rate=0,
        sim_time=3000,
        print_interval=1.,
        monomer_reservoir=5000,
        monomer_lifetimes=True,
    )
    run_params.frap_time = run_params.sim_time / 10

    cgc_optimizer = MultiTargetOptimizer(
        initial_params=run_params,
        target_distribution=probabilities,
        optimise_params=optimised_params,
        working_dir=ARGS.run_dir,
        pad_mode='random',
        ka_units=False,
    )
    cgc_optimizer.set_target_distribution(target_bins, interp_target)
    cgc_optimizer.set_target_speed(35.34, n_last=None)  # from Dunajova et al.
    cgc_optimizer.set_target_half_recovery_time(5.00)  # from Dunajova et al.

    values = [optimal[param] for param in optimised_params]
    if not ARGS.rerun and _matching_run_exists(cgc_optimizer, values):
        print(f"Re-using the simulation in {ARGS.run_dir} (pass --rerun to simulate again).")
        def set_parameters_only(*run_values):
            cgc_optimizer._current_param_dict = cgc_optimizer.initial_params.to_dict()
            cgc_optimizer._current_param_dict.update(dict(zip(cgc_optimizer.optimise_params, run_values)))
        cgc_optimizer.run_solver = set_parameters_only
    elif Path(ARGS.run_dir).resolve() == deposited_run_dir.resolve():
        sys.exit(f"{deposited_run_dir} does not hold a run with the optimal parameters; not overwriting the deposited run. "
                 "Pass --rerun to simulate in notebooks/cgc_optimizer_run.")
    else:
        print(f"Simulating the optimum in {ARGS.run_dir} ...")

    cgc_optimizer.cost(*values)
    return cgc_optimizer, cgc_optimizer.history[-1]


def _matching_run_exists(cgc_optimizer: MultiTargetOptimizer, values) -> bool:
    input_file = Path(cgc_optimizer.working_dir) / cgc_optimizer.working_input_file
    if not input_file.exists() or not (Path(cgc_optimizer.working_dir) / "gillespie_monomer_lifetimes.bin").exists():
        return False
    expected = cgc_optimizer.initial_params.to_dict()
    expected.update(dict(zip(cgc_optimizer.optimise_params, values)))
    existing = json.loads(input_file.read_text())
    return all(
        np.isclose(existing.get(key), value) if isinstance(value, (int, float)) and not isinstance(value, bool)
        else existing.get(key) == value
        for key, value in expected.items() if value is not None
    )


def median_from_pdf(pdf, centers):
    d = np.diff(centers)
    edges = np.empty(len(centers) + 1)
    edges[1:-1] = centers[:-1] + d / 2
    edges[0] = centers[0] - d[0] / 2
    edges[-1] = centers[-1] + d[-1] / 2
    cdf = np.cumsum(pdf * np.diff(edges))
    if cdf[-1] == 0:
        return np.nan, cdf
    cdf /= cdf[-1]
    return np.interp(0.5, cdf, centers), cdf


def figure_a(cgc_optimizer, result, target_bin_centers, interp_target):
    """Panel a: simulated vs. experimental monomer lifetimes, speed and half-recovery time."""
    speed = result['speed']
    half_recovery_time = result['half_recovery_time']

    # only the last 25 % of lifetimes, the start of the run is not in steady state
    n_total = len(CGCAnalysis.load_timestep_file(cgc_optimizer.working_dir / "gillespie_monomer_lifetimes.bin"))
    last_lifetimes_dist, _ = cgc_optimizer.get_lifetime_distribution(bins=cgc_optimizer.target_bins, n_last=n_total//4)

    med_sim, _ = median_from_pdf(last_lifetimes_dist, target_bin_centers)
    med_exp, _ = median_from_pdf(interp_target, target_bin_centers)
    print(f"Treadmilling speed: {speed:.2f}, half recovery time: {half_recovery_time:.2f}")

    fig, ax = plt.subplots(figsize=(page_width/2.05, 3))
    ax.plot(target_bin_centers, last_lifetimes_dist, label=f"simulated, med: {med_sim:.2f}s", linewidth=linewidth)
    ax.plot(target_bin_centers, interp_target, 'xk', label=f"experimental, med: {med_exp:.2f}s", linewidth=linewidth)
    ax.axvline(med_sim, color='tab:blue', linestyle='--', label=None, linewidth=linewidth)
    ax.axvline(med_exp, color='k', linestyle='--', label=None, linewidth=linewidth)

    ax.set_xlabel('Monomer lifetime (s)')
    ax.set_ylabel(r"$\rho$")
    ax.set_title("Lifetime distribution for optimised parameters")

    handles, _ = ax.get_legend_handles_labels()
    # `speed` / `half_recovery_time` are the simulated values, the optimisation targets are the experimental ones
    speed_handles = [
        Line2D([], [], linestyle='none', label=fr"$v^{{\text{{exp}}}}$: {cgc_optimizer.speed_params.target_speed:.2f}, $v^{{\text{{sim}}}}$: {speed:.2f}"),
        Line2D([], [], linestyle='none', label=fr"$\tau^{{\text{{exp}}}}_{{1/2}}$: {cgc_optimizer.frap_params.target_half_recovery_time:.2f}, $\tau^{{\text{{sim}}}}_{{1/2}}$: {half_recovery_time:.2f}"),
    ]
    ax.legend(handles=handles + speed_handles, frameon=False, ncol=1)
    bs_putils.FigureStyle.save_figure(fig, ARGS.outdir / 'optimise_params_experimental_multitarget.pdf')


def figure_b(cgc_optimizer):
    """Panel b: filament number and length distributions of the optimum."""
    statistics = CGCAnalysis.calculate_statistics(cgc_optimizer.working_dir)
    effective_rates = CGCAnalysis.calculate_effective_rates(cgc_optimizer.working_dir)
    print(f"Effective treadmilling rate {effective_rates[3]/statistics['mean_polymer_count']} mon/s")

    polymer_bin_edges, polymer_hist, length_bin_edges, length_hist = CGCAnalysis.calculate_mf_distributions(cgc_optimizer.working_dir)

    fig, axes = plt.subplots(1, 2, figsize=(page_width/2.05, 3), sharey=True)
    axes[0].bar(0.5 * (polymer_bin_edges[1:] + polymer_bin_edges[:-1]), polymer_hist, width=np.diff(polymer_bin_edges)*1.25, align='center')
    axes[0].set_xlabel(r'$N_{\text{fil}}$')
    axes[0].set_ylabel(r'$\rho$')
    axes[1].bar(0.5 * (length_bin_edges[1:] + length_bin_edges[:-1]), length_hist, width=np.diff(length_bin_edges)*1.25, align='center')
    axes[1].set_xlabel(r'$L_{\text{fil}}$ (FtsZ)')
    axes[0].set_xlim((30, 120))
    axes[1].set_xlim((-10, 200))
    bs_putils.FigureStyle.save_figure(fig, ARGS.outdir / 'optimise_params_experimental_multitarget_distributions.pdf')


def figure_c(optimal: dict):
    """Panel c: PCA of log10(parameters / optimum) over the optimisation history, coloured by cost and parameters."""
    history_df = pd.DataFrame(json.load((optimisation_dir / "history.json").open()))
    history_df['addition_rate'] = history_df['values'].apply(lambda x: x[2])
    history_df['hydrolysis_rate'] = history_df['values'].apply(lambda x: x[0]) * history_df['addition_rate']
    history_df['dissociation_rate'] = history_df['values'].apply(lambda x: x[1]) * history_df['addition_rate']
    history_df['poly_mono_fraction'] = history_df['values'].apply(lambda x: x[3])

    labels = [
        rf'${param}/{param}^{{opt}}$' for param in [r'k_{\text{hyd}}', r'k_{\text{off}}', r'k_{\text{on}}', r'K_{\text{nuc}}']
    ]
    log_diff_data = np.log10(history_df[optimised_params].values / np.array([optimal[param] for param in optimised_params]))
    costs = history_df['cost'].values

    pca = PCA(n_components=2)
    pca_result = pca.fit_transform(StandardScaler().fit_transform(log_diff_data))

    fig = plt.figure(figsize=(page_width/1.1, 3))
    outer = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.1)

    # left: large PCA coloured by log cost
    ax_left = fig.add_subplot(outer[0, 0])
    scatter0 = ax_left.scatter(pca_result[:, 0], pca_result[:, 1], c=np.log10(costs), cmap="viridis", s=80, alpha=0.8)
    ax_left.set_xlabel('PCA 1')
    ax_left.set_ylabel('PCA 2')
    ax_left.set_title("cost")
    cb = fig.colorbar(scatter0, ax=ax_left, label=r'$\log_{10}$ (a.u.)')
    cb.set_ticks([])

    # right: 2 x 2 grid coloured by the parameters
    right = outer[0, 1].subgridspec(2, 2, wspace=0.05, hspace=0.05)
    for i in range(len(optimised_params)):
        ax = fig.add_subplot(right[i // 2, i % 2])
        ax.scatter(pca_result[:, 0], pca_result[:, 1], c=log_diff_data[:, i], cmap="viridis", s=50, alpha=0.8)
        ax.tick_params(axis='both', which='major', bottom=False, top=False, left=False, right=False, labelbottom=False, labelleft=False)
        ax.set_title(labels[i], fontsize=fontsize)

    bs_putils.FigureStyle.save_figure(fig, ARGS.outdir / 'optimise_params_experimental_multitarget_pca.pdf')
    print(f"PC1 loadings: {dict(zip(optimised_params, pca.components_[0]))}")
    print(f"PC2 loadings: {dict(zip(optimised_params, pca.components_[1]))}")


def main():
    ARGS.outdir.mkdir(parents=True, exist_ok=True)
    probabilities, target_bins, target_bin_centers, interp_target = load_experimental_lifetimes()
    optimal = load_optimal_parameters()
    cgc_optimizer, result = evaluate_optimum(optimal, probabilities, target_bins, interp_target)
    figure_a(cgc_optimizer, result, target_bin_centers, interp_target)
    figure_b(cgc_optimizer)
    figure_c(optimal)


if __name__ == "__main__":
    main()
