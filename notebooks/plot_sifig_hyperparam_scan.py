"""Panels of SI figure ``sifig_hyperparam_scan`` (treadmilling parameter scan), from ``analyse_param_scan.ipynb``.

Transcribes the notebook sections, one PDF per hydrolysis rate (k_hyd = 0.137 1/s is panel a, k_hyd = 4 1/s panel b):

    I    GTPase activity: velocity        -> param_scan_velocity_hydrolysis_rate_<k_hyd>.pdf
    II   GTPase activity: recovery times  -> param_scan_recovery_times_hydrolysis_rate_<k_hyd>.pdf
    III  Lifetime distributions           -> lifetime_hist_<K_nuc>_<k_hyd>.pdf   (SI: K_nuc = 100 for a, 1000 for b)

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/plot_sifig_hyperparam_scan.py                 # writes to notebooks/param_scan_outputs/
    python notebooks/plot_sifig_hyperparam_scan.py --no-prettyfig  # plain matplotlib, no LaTeX

Data: ``experiments/mf_pmfrac_onrate_meashyds_sonuc_setoff`` (evaluations locally, the raw ``gillespie_frap.bin`` and
``gillespie_monomer_lifetimes.bin`` from the NFSSync mirror if they are not kept locally) and the experimental data of
Dunajova et al. in ``experimental_data``.
"""
import argparse
import ctypes
import itertools as it
import json
import sys
from pathlib import Path

NOTEBOOK_DIR = Path(__file__).resolve().parent
EXPERIMENTS_DIR = NOTEBOOK_DIR.parent / "experiments"
NFSSYNC_EXPERIMENTS = Path('/drives/fwodacze/home/NFSSync/capped_filaments/experiments/experiments')

# prettyfig has to be loaded before matplotlib.pyplot is imported
_parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
_parser.add_argument("--outdir", type=Path, default=NOTEBOOK_DIR / "param_scan_outputs", help="output directory")
_parser.add_argument("--no-prettyfig", action="store_true", help="skip the LaTeX/pgf set-up of prettyfig.py")
_parser.add_argument("--font", default="Arial", help="font passed to prettyfig (default: Arial)")
ARGS = _parser.parse_args()

if not ARGS.no_prettyfig:
    sys.path.insert(0, str(NOTEBOOK_DIR))
    from prettyfig import load_pretty_figure_setup
    load_pretty_figure_setup(font=ARGS.font)

import numpy as np
import matplotlib as mpl
if ARGS.no_prettyfig:
    mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
import pandas as pd

from capped_filaments.cgc_interface import CGCAnalysis, MultiFilamentParameters

# ======================================================================================================
# Figure setup (as in analyse_param_scan.ipynb)
# ======================================================================================================
fontsize = 10
page_width = 8.26  # inches, 21 cm, A4
linewidth = 2
plt.rcParams.update({'font.size': fontsize})

experiment_path = EXPERIMENTS_DIR / "mf_pmfrac_onrate_meashyds_sonuc_setoff"
varied_params = ['poly_mono_fraction', 'addition_rate']

xaxis_param = 'poly_mono_fraction'
xaxis_label = r"$K_{\text{nuc}}$"
color_param = 'addition_rate'
color_label = r"$k_{\text{on}}$ (s$^{-1}$"
plot_param = 'hydrolysis_rate'
plot_label = r"$k_{\text{hyd}}$"
cmap = plt.cm.viridis


def raw_file(run_dir: Path, name: str) -> Path:
    """A raw output file of a run: the local one, or its NFSSync mirror."""
    local = run_dir / name
    if local.exists():
        return local
    return NFSSYNC_EXPERIMENTS / str(run_dir).split('experiments', 1)[-1].lstrip('/\\') / name


def evaluations_loader(results_dir: Path) -> dict:
    results = {}
    evaluations_path = results_dir / "evaluations"
    if not evaluations_path.exists():
        print(f"Evaluations directory not found in {results_dir}, skipping loading evaluations.")
        return results

    results.update(json.loads((evaluations_path / 'statistics.json').read_text()))
    for mf_stat in ['polymer_bin_edges', 'polymer_hist', 'length_bin_edges', 'length_hist']:
        results[mf_stat] = pd.read_csv(evaluations_path / f"{mf_stat}.csv")
    results['effective_rates'] = np.loadtxt(evaluations_path / "effective_rates.csv", skiprows=1, delimiter=',')

    frap_results = np.loadtxt(evaluations_path / "half_recovery_times.csv", delimiter=',', skiprows=1)
    results['frap_times'] = frap_results[:, 0]
    results['half_recovery_times'] = frap_results[:, 1]

    fluorescence_mmap = np.memmap(raw_file(results_dir, "gillespie_frap.bin"), mode='r', dtype=ctypes.c_uint32)
    results['mean_fluorescence'] = np.mean(fluorescence_mmap[-50000:])
    return results


def load_simulations() -> pd.DataFrame:
    results_list: list[dict] = []
    for ii_dir, subdir in enumerate(sorted(experiment_path.glob('ron*'))[::-1]):
        with open(subdir / "cgc_input.json", "r") as f:
            params = MultiFilamentParameters(**json.load(f))
        if params.addition_rate <= 1e-1:
            print(f"Skipping {subdir} due to low addition rate ({params.addition_rate}).")
            continue

        params_dict = params.to_dict()
        params_dict['dirpath'] = str(subdir)
        params_dict['run_index'] = ii_dir
        try:
            results = evaluations_loader(subdir)
        except Exception as error:
            print(f"Error in loading evaluations for {subdir.name}: {error}")
            results = {}
        if not results:
            print(f"Skipping {subdir} due to missing evaluations.")
            continue

        results.update(params_dict)
        results_list.append(results)

    results_df = pd.DataFrame(results_list)
    results_df.sort_values(by=varied_params, inplace=True)
    results_df.reset_index(inplace=True, drop=True)
    return results_df


def load_experimental_data():
    experiment_dir = NOTEBOOK_DIR / 'experimental_data'

    lifetime_dist = pd.read_csv(experiment_dir / 'lifetime_probabilities_rad6.csv')
    probabilities = lifetime_dist['count'].values
    lifetime_bin_centers = lifetime_dist['TRACK_DURATION'].values
    bin_selector = lifetime_bin_centers > 0
    lifetime_bin_centers = lifetime_bin_centers[bin_selector]
    probabilities = probabilities[bin_selector]
    lifetime_bins = lifetime_bin_centers - 0.25
    lifetime_bins = np.append(lifetime_bins, lifetime_bins[-1] + 1)
    target_bins = lifetime_bins
    target_bin_centers = 0.5 * (target_bins[1:] + target_bins[:-1])
    probabilities /= np.trapezoid(probabilities, target_bin_centers)

    velocities_df = pd.read_csv(experiment_dir / 'dunajova_velocities.csv', skiprows=2, delimiter=';', comment='#')
    velocities_df = velocities_df.melt(var_name='concentration', value_name='velocity')
    velocities_df['concentration'] = velocities_df['concentration'].str.replace(',', '.').astype(float)
    velocities_df['velocity'] = velocities_df['velocity'].str.replace(',', '.').astype(float)
    velocities_df.dropna(inplace=True)

    recovery_times_df = pd.read_csv(experiment_dir / 'dunajova_recovery_times.csv', delimiter=';', header=0, comment='#')
    recovery_times_df.rename(columns={
        'FtsZ WT concentration[µM]': 'concentration',
        'FtsZ halftime recovery [s]': 'halfway_recovery_time'
    }, inplace=True)
    recovery_times_df['concentration'] = recovery_times_df['concentration'].str.replace(',', '.').astype(float)
    recovery_times_df['halfway_recovery_time'] = recovery_times_df['halfway_recovery_time'].str.replace(',', '.').astype(float)

    return probabilities, target_bins, target_bin_centers, velocities_df, recovery_times_df


def calc_lifetime_histogram(run_dir: Path, lifetime_bins: np.ndarray):
    lifetime_path = raw_file(run_dir, "gillespie_monomer_lifetimes.bin")
    if not lifetime_path.exists():
        print(f"Lifetime file not found for {run_dir.name}, skipping.")
        return None
    monomer_lifetimes = CGCAnalysis._get_timestep_mmap(lifetime_path)[-50_000:]
    density, _ = np.histogram(monomer_lifetimes, bins=lifetime_bins, density=True)
    return density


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
            density = calc_lifetime_histogram(Path(row['dirpath']), target_bins)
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
        fig.savefig(path, dpi=300)
        plt.close(fig)
        print(f"wrote {path}")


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
        fig.savefig(path, dpi=300, bbox_inches='tight')
        plt.close(fig)
        print(f"wrote {path}")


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
        fig.savefig(path, dpi=300, bbox_inches='tight')
        plt.close(fig)
        print(f"wrote {path}")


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
