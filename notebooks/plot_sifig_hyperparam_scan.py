"""Panels of SI figure ``sifig_hyperparam_scan`` (treadmilling parameter scan), from ``analyse_param_scan.ipynb``.

Transcribes the notebook sections, one PDF per hydrolysis rate (k_hyd = 0.137 1/s is panel a, k_hyd = 4 1/s panel b):

    I    GTPase activity: velocity        -> param_scan_velocity_hydrolysis_rate_<k_hyd>.pdf
    II   GTPase activity: recovery times  -> param_scan_recovery_times_hydrolysis_rate_<k_hyd>.pdf
    III  Lifetime distributions           -> lifetime_hist_<K_nuc>_<k_hyd>.pdf   (SI: K_nuc = 100 for a, 1000 for b)

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/plot_sifig_hyperparam_scan.py                 # writes to figures/sifig_hyperparam_scan/
    python notebooks/plot_sifig_hyperparam_scan.py --no-prettyfig  # plain matplotlib, no LaTeX

Data: ``experiments/mf_pmfrac_onrate_meashyds_sonuc_setoff`` (evaluations locally, the raw ``gillespie_frap.bin`` and
``gillespie_monomer_lifetimes.bin`` from ``raw_data_dir`` of ``local_settings.json`` if they are not kept locally) and the experimental data of
Dunajova et al. in ``experimental_data``.
"""
import itertools as it
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plotting_utils as bs_putils

# the figure style (prettyfig or plain matplotlib) has to be activated before matplotlib.pyplot is imported
ARGS = bs_putils.FigureStyle.parse_script_args(bs_putils.FigureStyle.script_argparser(__doc__.split("\n")[0], outdir=bs_putils.Paths.FIGURES_DIR / "sifig_hyperparam_scan"))

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D


# ======================================================================================================
# Figure setup (as in analyse_param_scan.ipynb)
# ======================================================================================================
fontsize = bs_putils.SI_LAYOUT.apply().fontsize
page_width = bs_putils.SI_LAYOUT.page_width
linewidth = bs_putils.SI_LAYOUT.linewidth

experiment_path = bs_putils.Paths.EXPERIMENTS_DIR / "mf_pmfrac_onrate_meashyds_sonuc_setoff"
varied_params = ['poly_mono_fraction', 'addition_rate']

xaxis_param = 'poly_mono_fraction'
xaxis_label = r"$K_{\text{nuc}}$"
color_param = 'addition_rate'
color_label = r"$k_{\text{on}}$ (s$^{-1}$"
plot_param = 'hydrolysis_rate'
plot_label = r"$k_{\text{hyd}}$"
cmap = plt.cm.viridis


def load_simulations():
    return bs_putils.SimulationLoaders.load_param_scan_results(experiment_path, sort_by=varied_params)


def load_experimental_data():
    lifetime_bin_centers, probabilities, target_bins = bs_putils.ExperimentLoaders.load_lifetime_distribution(drop_zero_bins=True)
    target_bin_centers = 0.5 * (target_bins[1:] + target_bins[:-1])
    probabilities /= np.trapezoid(probabilities, target_bin_centers)
    return probabilities, target_bins, target_bin_centers, bs_putils.ExperimentLoaders.load_dunajova_velocities(), bs_putils.ExperimentLoaders.load_dunajova_recovery_times()


def figures_lifetimes(results_df, norm, probabilities, target_bins, target_bin_centers):
    """Panels III: monomer lifetime distributions, one PDF per (K_nuc, k_hyd)."""
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    unique_plot_params = np.sort(results_df[plot_param].unique())
    unique_xaxis_values = np.sort(results_df[xaxis_param].unique())

    for plot_value, xaxis_value in it.product(unique_plot_params, unique_xaxis_values):
        subset_df = results_df[(results_df[xaxis_param] == xaxis_value) & (results_df[plot_param] == plot_value)].sort_values(color_param)
        fig, ax = plt.subplots(figsize=(page_width/2.05, 3))
        ax.plot(target_bin_centers, probabilities, 'g--', linewidth=linewidth, label='experimental')

        for _, row in subset_df.iterrows():
            density, _, _ = bs_putils.SimulationLoaders.calc_lifetime_histogram(Path(row['dirpath']), target_bins)
            if density is None:
                continue
            ax.plot(target_bin_centers, density, color=cmap(norm(row[color_param])), linewidth=linewidth)

        ax.set_xlabel("Lifetime (s)", fontsize=fontsize)
        ax.set_ylabel(r"$\rho$", fontsize=fontsize)
        ax.set_title(f"{xaxis_label}={xaxis_value:.3g}, {plot_label}={plot_value:.3g}" + r"s$^{-1}$", fontsize=fontsize)
        probrange = np.max(probabilities) - np.min(probabilities)
        ax.set_ylim((np.min(probabilities) - 0.1 * probrange, np.max(probabilities) + 0.1 * probrange))
        fig.colorbar(sm, ax=ax, label=color_label, shrink=0.66)
        ax.legend(handles=[
            Line2D([0], [0], color='k', linestyle='--', lw=2, label="experimental"),
            Line2D([0], [0], color='k', linestyle='-', label="simulation"),
        ], fontsize=fontsize, loc='best', frameon=False)

        path = ARGS.outdir / f"lifetime_hist_{xaxis_value:.3g}_{plot_value:.3g}.pdf"
        bs_putils.FigureStyle.save_figure(fig, path, bbox_inches=None)


def figures_velocity(results_df, norm, velocities_df):
    """Panels I: treadmilling velocity k_on (1 - N_FtsZ/N~_FtsZ) * 5 nm vs. K_nuc."""
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    velocity_conc = 1.25
    velocity_target_df = velocities_df[velocities_df['concentration'] == velocity_conc]
    mean_vel, std_vel = velocity_target_df['velocity'].mean(), velocity_target_df['velocity'].std()

    for plot_value in np.sort(results_df[plot_param].unique()):
        fig, ax = plt.subplots(1, 1, figsize=(4, 2))
        for color_param_value in sorted(results_df[color_param].unique()):
            color_df = results_df[(results_df[color_param] == color_param_value) & (results_df[plot_param] == plot_value)]
            reservoir_fill = 1 - color_df['mean_fluorescence'].values / color_df['monomer_reservoir']
            effective_rates = color_df['addition_rate'] * reservoir_fill
            velocities = effective_rates * 5  # nm/s, monomer size 5 nm
            if effective_rates.any():
                ax.plot(color_df[xaxis_param].values, velocities, marker='o', color=cmap(norm(color_param_value)), linewidth=linewidth)

        ax.set_xlabel(xaxis_label, fontsize=fontsize)
        ax.set_ylabel(r"Velocity (nm/s)", fontsize=fontsize)
        ax.set_xscale('log')
        ax.set_yscale('log')
        xlim = ax.get_xlim()
        ax.axhline(y=mean_vel, xmin=0, xmax=1, color='gray', linestyle='--', linewidth=linewidth)
        ax.fill_between(xlim, mean_vel - std_vel, mean_vel + std_vel, alpha=0.2, color='gray')
        ax.set_xlim(xlim)
        ax.set_title(f"{plot_label}={plot_value:.3g}" + r"s$^{-1}$", fontsize=fontsize)
        ax.set_ylim(ax.get_ylim()[0], ax.get_ylim()[1]*10)
        fig.colorbar(sm, ax=ax, label=color_label, pad=0.01)

        path = ARGS.outdir / f"param_scan_velocity_{plot_param}_{plot_value}.pdf"
        bs_putils.FigureStyle.save_figure(fig, path)


def figures_recovery_times(results_df, norm, recovery_times_df):
    """Panels II: in silico FRAP half-recovery times vs. K_nuc."""
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    recovery_conc = 1.15
    rt_target_df = recovery_times_df[recovery_times_df['concentration'] == recovery_conc]
    recovery_mean, recovery_std = np.mean(rt_target_df['halfway_recovery_time']), np.std(rt_target_df['halfway_recovery_time'])

    for plot_value in np.sort(results_df[plot_param].unique()):
        fig, ax = plt.subplots(figsize=(page_width/2.05, 2))
        plot_df = results_df[results_df[plot_param] == plot_value].copy()
        plot_df["mean_recovery_time"] = plot_df["half_recovery_times"].apply(lambda x: np.nanmean(np.asarray(x, dtype=float)))
        plot_df["std_recovery_time"] = plot_df["half_recovery_times"].apply(lambda x: np.nanstd(np.asarray(x, dtype=float), ddof=1))

        for cval, grp in plot_df.groupby(color_param):
            grp = grp.sort_values(xaxis_param)
            ax.errorbar(
                grp[xaxis_param].values, grp["mean_recovery_time"].values, yerr=grp["std_recovery_time"].values,
                marker="o", linestyle="-", color=cmap(norm(cval)), capsize=3, linewidth=linewidth,
            )

        ax.set_title(f"{plot_label}={plot_value:.3g}" + r"s$^{-1}$", fontsize=fontsize)
        ax.set_xlabel(xaxis_label, fontsize=fontsize)
        ax.set_ylabel("Half-recovery time (s)", fontsize=fontsize)
        ax.set_xscale("log")
        xlim = ax.get_xlim()
        ax.axhline(y=recovery_mean, xmin=0, xmax=1, color='gray', linestyle='--', linewidth=linewidth)
        ax.fill_between(xlim, recovery_mean - recovery_std, recovery_mean + recovery_std, alpha=0.2, color='gray')
        ax.set_xlim(xlim)
        ax.set_yscale('log')
        fig.colorbar(sm, ax=ax, label=color_label, pad=0.01)

        path = ARGS.outdir / f"param_scan_recovery_times_{plot_param}_{plot_value}.pdf"
        bs_putils.FigureStyle.save_figure(fig, path)


def main():
    ARGS.outdir.mkdir(parents=True, exist_ok=True)
    results_df = load_simulations()
    probabilities, target_bins, target_bin_centers, velocities_df, recovery_times_df = load_experimental_data()
    norm = LogNorm(vmin=max(results_df[color_param].min(), 1e-12), vmax=results_df[color_param].max())

    figures_lifetimes(results_df, norm, probabilities, target_bins, target_bin_centers)
    figures_velocity(results_df, norm, velocities_df)
    figures_recovery_times(results_df, norm, recovery_times_df)


if __name__ == "__main__":
    main()
