"""Supplementary Movie S7 (stochastic simulation of treadmilling filaments), from ``visualise_run.ipynb``.

Transcribes the notebook section "Multi Filament / Plotting": a video of a visualisation run with
    a) the free FtsZ / regulator fractions and the filament assembly,
    b) the mean time between events of each reaction,
    c) the current and the time-averaged filament length distribution
-> ``cgc_visualisation.mp4`` (``.gif`` if ffmpeg is not available).

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/make_movie_s7.py                          # writes figures/movie_s7/cgc_visualisation.mp4
    python notebooks/make_movie_s7.py --out /tmp/movie_s7.mp4
    python notebooks/make_movie_s7.py --run-dir experiments/mf_visualize --fps 10

Data: ``visualisation.txt`` and the binary outputs of a run written with ``print_mode: "visualise"``
(default ``experiments/mf_visualize``). Fig. 5b uses snapshots of the same run, see ``plot_filament_snapshots.py``.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plotting_utils as bs_putils

# plain matplotlib with the Agg backend (no prettyfig), selected before matplotlib.pyplot is imported
_parser = bs_putils.FigureStyle.script_argparser(__doc__.split("\n")[0], prettyfig=False)
_parser.add_argument("--run-dir", type=Path, default=bs_putils.Paths.EXPERIMENTS_DIR / "mf_visualize", help="visualisation run directory")
_parser.add_argument("--out", type=Path, default=bs_putils.Paths.FIGURES_DIR / "movie_s7" / "cgc_visualisation.mp4", help="output video (.mp4, or .gif without ffmpeg)")
_parser.add_argument("--fps", type=int, default=10, help="frames per second")
ARGS = bs_putils.FigureStyle.parse_script_args(_parser)

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator


# settings of the video (as in visualise_run.ipynb)
reaction_names = {0: 'nuc', 1: 'denuc', 3: 'on', 4: 'off', 2: 'hyd'}  # reaction indices of MultiFilament (lib/gillespie_solver/multi_filament.cpp)
frame_stride = 1           # animate every n-th frame
frame_max = 1000           # maximum number of frames to animate, None for all
rate_window = 200.         # [k_on^-1] window before each frame for the bar chart
max_display_length = 40
max_display_polymers = 40  # None shows all polymers

colors = bs_putils.CGCVisualiser.MONOMER_COLORS  # empty, GTP, GDP, capper
bar_color = '#555555'


def make_movie(run_dir: Path, out_path: Path, fps: int):
    cgc_vis = bs_putils.CGCVisualiser(run_dir)
    frame_times, frame_array = cgc_vis.load_frames()
    step_times, reactions = cgc_vis.load_steps()
    cgc_input = json.loads((cgc_vis.run_directory / 'cgc_input.json').read_text())

    frames = np.arange(0, len(frame_times), frame_stride)
    if frame_max is not None:
        frames = frames[:frame_max]
    window_times = bs_putils.CGCVisualiser.window_times(step_times, reactions, frame_times, rate_window, reaction_names)
    lengths_per_frame = [bs_putils.CGCVisualiser.filament_lengths(frame_array[ii]) for ii in range(len(frame_array))]

    cmap, norm = bs_putils.CGCVisualiser.monomer_cmap_norm(colors)

    # free monomers (GTP/GDP) and cappers in the reservoir, as fraction of the reservoir size
    reservoirs = np.array([cgc_input['monomer_reservoir'], cgc_input['capper_reservoir']])
    free_per_frame = reservoirs - np.stack([
        np.sum((frame_array == 0) | (frame_array == 1), axis=(1, 2)),
        np.sum(frame_array == 2, axis=(1, 2)),
    ], axis=1)

    # length distribution, bins and limits fixed over the whole video
    max_length = max((lengths.max() for lengths in lengths_per_frame if len(lengths)), default=1)
    length_bins = np.arange(0.5, max_length + 1.5)
    length_counts = np.array([np.histogram(lengths, bins=length_bins)[0] for lengths in lengths_per_frame])
    # mean distribution over all frames up to (and including) each frame, in counts per frame
    mean_counts = np.cumsum(length_counts, axis=0) / np.arange(1, len(length_counts) + 1)[:, None]
    hist_max = max(length_counts[frames].max(), mean_counts[frames].max(), 1)

    # log scale limits of the mean-time bar chart fixed over the whole video
    finite_times = window_times[frames][np.isfinite(window_times[frames])]

    fig = plt.figure(figsize=(8, 4), layout='constrained')
    grid = fig.add_gridspec(2, 2, width_ratios=[1.3, 1])
    left_grid = grid[:, 0].subgridspec(2, 1, height_ratios=[1, 6])
    ax_res = fig.add_subplot(left_grid[0])
    ax_fil = fig.add_subplot(left_grid[1])
    ax_bar = fig.add_subplot(grid[0, 1])
    ax_len = fig.add_subplot(grid[1, 1])

    # filament assembly
    cax = ax_fil.matshow(frame_array[frames[0]], cmap=cmap, norm=norm, aspect='auto')
    ax_fil.set_xlim((-0.5, max_display_length))
    ax_fil.set_ylim((max_display_polymers or frame_array.shape[1], -0.5))
    ax_fil.set_ylabel('Polymer index')
    ax_fil.set_xlabel('Monomer index')
    ax_fil.xaxis.set_tick_params(which='both', top=False, bottom=True, labelbottom=True, labeltop=False)
    legend = ax_fil.legend(
        handles=[
            Line2D([0], [0], marker='s', color=color, label=label, markerfacecolor=color, markersize=6, linestyle='')
            for color, label in zip(colors[1:], ['GTP', 'GDP', 'reg.'])
        ],
        loc='upper right'
    )
    textbox = ax_fil.text(
        0.98, 0.03, '', transform=ax_fil.transAxes, ha='right', va='bottom', color='k',
        bbox=dict(facecolor='white', alpha=0.5, boxstyle='round,pad=0.5')
    )

    # free FtsZ / regulators
    res_bars = ax_res.barh([0, 1], free_per_frame[frames[0]] / reservoirs, color=[colors[1], colors[3]], height=0.7)
    ax_res.set_xlim(0, 1)
    ax_res.set_ylim(1.5, -0.5)
    ax_res.set_yticks([0, 1], ['FtsZ', 'reg.'])
    ax_res.set_xlabel('Free FtsZ/reg. frac.', labelpad=1)
    ax_res.set_title("Simulated system")
    ax_res.spines[['top', 'right']].set_visible(False)
    res_texts = [
        ax_res.text(0.5, y, '', transform=ax_res.get_yaxis_transform(), ha='left', va='center', fontsize='small')
        for y in (0, 1)
    ]

    # mean times between events
    bar_labels = [r'$\Delta t$'] + list(reaction_names.values())
    bars = ax_bar.bar(np.arange(len(bar_labels)), np.nan_to_num(window_times[frames[0]]), color=bar_color, width=0.6)
    ax_bar.set_yscale('log')
    ax_bar.set_ylim(finite_times.min() / 2, finite_times.max() * 2)
    ax_bar.set_xticks(np.arange(len(bar_labels)), bar_labels, rotation=30, ha='right')
    ax_bar.set_ylabel(r'Mean time ($k_{\text{on}}^{-1}$)')
    ax_bar.set_title('Time between events')

    # length distributions
    hist_steps = ax_len.stairs(length_counts[frames[0]], length_bins, fill=True, color=bar_color, label='current')
    mean_line, = ax_len.plot(np.arange(1, max_length + 1), mean_counts[frames[0]], color=colors[1], lw=1.5, label='mean up to $t$')
    len_legend = ax_len.legend(loc='upper right', bbox_to_anchor=(1, 0.8), frameon=False, fontsize='small')
    ax_len.set_xlim(0, max_length + 1)
    ax_len.set_ylim(0, hist_max * 1.1)
    ax_len.set_xlabel(r'Filament length $L$')
    ax_len.set_ylabel('Count')
    ax_len.set_title("Filament length distributions")
    ax_len.yaxis.set_major_locator(MaxNLocator(integer=True))
    length_text = ax_len.text(0.98, 0.9, '', transform=ax_len.transAxes, ha='right', va='top')

    for ax in (ax_bar, ax_len):
        ax.spines[['top', 'right']].set_visible(False)
    for ax, label in zip((ax_res, ax_bar, ax_len), ['a)', 'b)', 'c)']):
        ax.set_title(label, loc='left', fontweight='bold')

    def update(ii_frame):
        cax.set_array(frame_array[ii_frame])
        textbox.set_text(f't = {frame_times[ii_frame]:.2f}' + r'$k_{\text{on}}^{-1}$')
        for res_bar, res_text, n_free, n_total in zip(res_bars, res_texts, free_per_frame[ii_frame], reservoirs):
            res_bar.set_width(n_free / n_total)
            res_text.set_text(f'{n_free}/{n_total}')
        for bar, time in zip(bars, window_times[ii_frame]):
            bar.set_height(time if np.isfinite(time) else 0.)
        lengths = lengths_per_frame[ii_frame]
        hist_steps.set_data(length_counts[ii_frame])
        mean_line.set_ydata(mean_counts[ii_frame])
        length_text.set_text(
            r'$N_{\text{fil}}$' + f' = {len(lengths)}, ' + r"$\langle L \rangle$" + f' = {lengths.mean():.1f}' if len(lengths) else 'n = 0'
        )
        return [cax, textbox, *res_bars, *res_texts, length_text, *bars, hist_steps, mean_line]

    # drawn over the filament image / histogram bars when blitting
    overlay_artists = [*ax_fil.spines.values(), ax_res.spines['left'], legend, textbox, len_legend]
    animated_artists = update(frames[0])
    written = bs_putils.CGCVisualiser.save_animation(fig, update, frames, animated_artists, out_path, fps=fps, overlay_artists=overlay_artists)
    print(f"wrote {written}")


if __name__ == "__main__":
    ARGS.out.parent.mkdir(parents=True, exist_ok=True)
    make_movie(ARGS.run_dir, ARGS.out, ARGS.fps)
