"""Panels of SI figure ``sifig_observables`` (in silico observables), from ``plot_xing_data.ipynb``.

Transcribes the notebook sections:

    Single target compare recovery time measures  -> xing_data_recovery_estimate.png   (panel a, Recovery)
    Single target length measurements             -> xing_data_fluorescence_limits.png (panel b, Fluorescence)

The SI figure was assembled from these two PNGs (axis labels were polished afterwards).

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/plot_sifig_observables.py                      # writes to figures/sifig_observables/
    python notebooks/plot_sifig_observables.py --export-data        # also the plotted values as CSV, next to the PNGs
    python notebooks/plot_sifig_observables.py --no-prettyfig       # plain matplotlib, no LaTeX

Command line options and figure setup are shared with ``plot_xing_data_main_figures.py``, loaders come from ``plotting_utils.py``.
Data: ``experiments/mf_ncappers_caprate_multitarget_capseq_highseq`` (capping + sequestration, k_cap = k_on).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plotting_utils as bs_putils
bs_putils.FigureStyle.figure_name = "sifig_observables"  # default --outdir of the shared parser: figures/sifig_observables
# parses --outdir/--no-prettyfig/--font and sets up prettyfig before pyplot is imported
import plot_xing_data_main_figures as mf

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D

page_width = mf.page_width
fontsize = mf.fontsize
linewidth = mf.linewidth
settings = mf.settings
run_labels = mf.run_labels

target_label = "capping + sequestering"
target_directory = "mf_ncappers_caprate_multitarget_capseq_highseq"


def load_target_runs() -> pd.DataFrame:
    """Runs of the capping + sequestration mechanism with capping multiplier 1."""
    results_list: list[dict] = []
    bs_putils.SimulationLoaders.load_results_from_dir(bs_putils.Paths.EXPERIMENTS_DIR / target_directory, results_list, label=target_label)
    results_df = pd.DataFrame(results_list)
    results_df['finished'] = results_df['finished'].fillna(False).astype(bool)
    results_df = results_df[results_df['finished']]
    results_df = results_df.sort_values(['capper_reservoir'])
    return results_df[(results_df["label"] == target_label) & (results_df['capping_multiplier'] == 1)].copy()


def figure_recovery_estimate(target_df: pd.DataFrame):
    """plot_xing_data.ipynb: "Single target compare recovery time measures"."""
    target_index = [index for index, label in enumerate(run_labels) if label == target_label][0]

    capping_fractions = (target_df["capper_reservoir"] / target_df["monomer_reservoir"]).to_numpy(dtype=float)
    order = np.argsort(capping_fractions)

    effective_on = np.asarray([row["effective_rates"][3] for _, row in target_df.iterrows()], dtype=float)
    monomer_reservoirs = target_df["monomer_reservoir"].to_numpy(dtype=float)

    if "mean_sequestrated" not in target_df.columns:
        print("Warning: 'mean_sequestrated' column not found in target_df. Sequestered fraction will be estimated.")
    nftsz_sequestered = target_df["mean_sequestrated"].to_numpy(dtype=float) if "mean_sequestrated" in target_df.columns else np.zeros_like(monomer_reservoirs)

    half_recovery_on_estimate = 1. / np.asarray(effective_on, dtype=float)
    half_recovery_on_estimate /= half_recovery_on_estimate[order][0]
    nmonomers = target_df["mean_fluorescence"].to_numpy(dtype=float) + nftsz_sequestered
    reservoir_fill_perc = 1 - (nmonomers / monomer_reservoirs)
    half_recovery_res_estimate = 1. / reservoir_fill_perc
    half_recovery_res_estimate /= half_recovery_res_estimate[order][0]

    mean_half_recovery_times = np.asarray([np.mean(row["half_recovery_times"]) for _, row in target_df.iterrows()], dtype=float)
    std_half_recovery_times = np.asarray([np.std(row["half_recovery_times"]) for _, row in target_df.iterrows()], dtype=float)
    capper_fraction = capping_fractions

    zero_xpos = np.min(capper_fraction[capper_fraction > 0]) / 2
    plot_fractions = capper_fraction.copy()
    plot_fractions[plot_fractions == 0] = zero_xpos
    order = np.argsort(plot_fractions)

    cmap = plt.get_cmap('viridis')
    norm = plt.Normalize(
        vmin=np.min(target_df['fluorescence_limits'].apply(lambda x: np.min(x))),
        vmax=np.max(target_df['fluorescence_limits'].apply(lambda x: np.max(x)))
    )
    unique_limits = np.unique(np.concatenate(target_df['fluorescence_limits'].to_numpy()))

    fig, ax = plt.subplots(1, 1, figsize=(page_width/2.05, 3))
    frap_ax = ax.twinx()

    ax.plot(
        plot_fractions[order], half_recovery_on_estimate[order], marker='',
        color='k', linestyle='--', label=r'$k^{\text{eff}}_{\text{on}}$', linewidth=linewidth
    )
    ax.plot(
        plot_fractions[order], half_recovery_res_estimate[order], marker='',
        color='k', linestyle='-.', label=r'1 - $N^*_{\text{FtsZ}} / \tilde{N}_{\text{FtsZ}}$', linewidth=linewidth
    )
    frap_ax.errorbar(
        plot_fractions[order], mean_half_recovery_times[order], yerr=std_half_recovery_times[order],
        marker='', linestyle='-', color=settings[target_index]['color'], label='mean half recovery time',
        linewidth=linewidth
    )

    for fluorescence_limit in unique_limits:
        half_recovery_times = np.asarray(
            [data[f'half_recovery_times{fluorescence_limit}'] for _, data in target_df.iterrows()], dtype=float
        )
        frap_ax.errorbar(
            plot_fractions[order], np.mean(half_recovery_times, axis=1)[order],
            yerr=np.std(half_recovery_times, axis=1)[order],
            marker='o', linestyle='', color=cmap(norm(fluorescence_limit)),
            label=f'fluorescence limit {fluorescence_limit}'
        )

    ax.set_ylim((-0.1, 2))
    frap_ax.set_ylim((-0.1*np.max(mean_half_recovery_times), 2*np.max(mean_half_recovery_times)))

    ax.set_xscale('log')
    ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False, labelsize=fontsize)
    xticks = 2**np.arange(np.round(np.log2(zero_xpos), 0), 1)
    xticklabels = [f"1/{int(1/x)}" for x in xticks]
    xticklabels = ["0"] + xticklabels[1:-1] + ["1"]
    ax.set_xticks(xticks[::2], labels=xticklabels[::2], fontsize=fontsize)
    ax.set_xlabel(r'regulator fraction $\tilde{N}_{\text{reg}}/\tilde{N}_{\text{FtsZ}}$', fontsize=fontsize)

    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), ax=ax, label='min. fluorescence length', pad=0.2, shrink=0.75)
    cb.set_ticks(unique_limits)

    ax.set_ylabel('recovery estimate (a.u.)', fontsize=fontsize)
    frap_ax.set_ylabel('half recovery time (s)', fontsize=fontsize, color=settings[target_index]['color'])
    frap_ax.tick_params(axis='y', labelcolor=settings[target_index]['color'], color=settings[target_index]['color'])

    handles, _ = ax.get_legend_handles_labels()
    handles.append(Line2D([0], [0], color=settings[target_index]['color'], linestyle='-', label='in-silico FRAP', linewidth=linewidth))
    ax.legend(handles=handles, fontsize=fontsize, frameon=False, loc='upper left', columnspacing=1)

    bs_putils.FigureStyle.save_figure(fig, mf.ARGS.outdir / "xing_data_recovery_estimate.png")


def figure_fluorescence_limits(target_df: pd.DataFrame):
    """plot_xing_data.ipynb: "Single target length measurements"."""
    target_index = [index for index, label in enumerate(run_labels) if label == target_label][0]

    fig, ax = plt.subplots(1, 1, figsize=(page_width/2.05, 3))

    capper_fractions = (target_df["capper_reservoir"] / target_df["monomer_reservoir"]).to_numpy(dtype=float)
    zero_xpos = np.min(capper_fractions[capper_fractions > 0]) / 2
    plot_fractions = capper_fractions.copy()
    plot_fractions[plot_fractions == 0] = zero_xpos

    plot_fluorescence = target_df["mean_fluorescence"].to_numpy(dtype=float)
    plot_fluorescence /= np.max(plot_fluorescence)
    ax.plot(
        plot_fractions, plot_fluorescence, marker='',
        color='k', linestyle=settings[target_index]['linestyle'], label='mean fluorescence', linewidth=linewidth
    )

    fluorescence_limits = [2, 3, 5, 10, 20, 40, 100]
    limit_cmap = plt.get_cmap('cividis')
    limit_norm = LogNorm(vmin=np.min(fluorescence_limits), vmax=np.max(fluorescence_limits))

    for plot_lower in fluorescence_limits:
        # fraction of FtsZ in filaments with L >= plot_lower, for each regulator fraction
        contributions = []
        for _, row in target_df.iterrows():
            length_hist = row['length_hist']
            hist_values = (length_hist.to_numpy() if isinstance(length_hist, pd.DataFrame) else np.asarray(length_hist)).squeeze()
            if hist_values.ndim > 1:
                hist_values = hist_values.ravel()

            if 'length_bin_edges' in row and isinstance(row['length_bin_edges'], pd.DataFrame):
                bin_edges = row['length_bin_edges'].to_numpy().squeeze()
            else:
                bin_edges = np.asarray(row['length_bin_edges']).squeeze() if 'length_bin_edges' in row else np.arange(len(hist_values) + 1)
            if bin_edges.ndim > 1:
                bin_edges = bin_edges.ravel()

            if len(bin_edges) == len(hist_values) + 1:
                x_values = 0.5 * (bin_edges[:-1] + bin_edges[1:])
            else:
                x_values = np.arange(len(hist_values))

            where_plot = x_values >= plot_lower
            if not np.any(where_plot):
                histogram_integrator = 0
            else:
                histogram_integrator = np.trapezoid(hist_values[where_plot]*x_values[where_plot], x_values[where_plot]) \
                    / np.trapezoid(hist_values*x_values, x_values)
            contributions.append(histogram_integrator)

        contributions = np.asarray(contributions) * target_df["mean_vis_monomers"]
        contributions /= np.max(contributions)
        ax.plot(
            plot_fractions, contributions, marker='',
            color=limit_cmap(limit_norm(plot_lower)), linestyle='-', linewidth=linewidth,
        )

    ax.set_xscale('log')
    xticks = 2**np.arange(np.round(np.log2(zero_xpos), 0), 1)
    xticklabels = [f"1/{int(1/x)}" for x in xticks]
    xticklabels = ["0"] + xticklabels[1:-1] + ["1"]
    ax.set_xticks(xticks[::2], labels=xticklabels[::2], fontsize=fontsize)
    ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False, labelsize=fontsize)
    ax.set_xlabel(r'regulator fraction $\tilde{N}_{\text{reg}}/\tilde{N}_{\text{FtsZ}}$', fontsize=fontsize)
    ax.set_ylabel('normalized flourescence (a.u.)', fontsize=fontsize)

    ax.legend(handles=[
        Line2D([0], [0], color='k', linestyle='--', label='in-silico fluorescence'),
        Line2D([0], [0], color='k', linestyle='-', label=r'$\frac{N^{\text{eff}}_{\text{FtsZ}}}{\langle L \rangle} \int_{L_{\min}}^{\infty} \rho(L) L dL$')
    ], fontsize=fontsize, frameon=False, loc='best')
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=limit_cmap, norm=limit_norm), ax=ax, label=r'$L_{\min}$ (FtsZ)', shrink=0.75)
    cb.ax.tick_params(which='minor', right=False, labelsize=fontsize)
    cb.set_ticks(fluorescence_limits, labels=[f'{lmin}' for lmin in fluorescence_limits], fontsize=fontsize)

    ax.set_ylim(ax.get_ylim()[0], 1.15*ax.get_ylim()[1])

    bs_putils.FigureStyle.save_figure(fig, mf.ARGS.outdir / "xing_data_fluorescence_limits.png")


def main():
    mf.ARGS.outdir = mf.ARGS.outdir.resolve()  # before the chdir below, so a relative --outdir is relative to the caller
    mf.ARGS.outdir.mkdir(parents=True, exist_ok=True)
    os.chdir(bs_putils.Paths.NOTEBOOK_DIR)
    target_df = load_target_runs()
    figure_recovery_estimate(target_df)
    figure_fluorescence_limits(target_df)


if __name__ == "__main__":
    main()
