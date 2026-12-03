"""Filament-panel snapshots of a visualisation run, from ``visualise_run.ipynb``, for the main figures.

Writes ``n_snapshots + 1`` PDFs (407 x 150 px at 96 px/in), one at every 1/n_snapshots of the animated frames (including the first
and last frame), showing only the filament assembly with a frameless legend and no time label:

    main_figures/cgc_visualisation_00of10.pdf ... cgc_visualisation_10of10.pdf

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/plot_filament_snapshots.py                      # writes to notebooks/main_figures/
    python notebooks/plot_filament_snapshots.py --no-prettyfig       # plain matplotlib, no LaTeX
    python notebooks/plot_filament_snapshots.py --run-dir experiments/mf_visualize

Data: ``visualisation.txt`` of a run written with ``print_mode: "visualise"`` (default ``experiments/mf_visualize``).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plotting_utils import NOTEBOOK_DIR, EXPERIMENTS_DIR, script_argparser, parse_script_args

# the figure style (prettyfig or plain matplotlib) has to be activated before matplotlib.pyplot is imported
_parser = script_argparser(__doc__.split("\n")[0], outdir=NOTEBOOK_DIR / "main_figures")
_parser.add_argument("--run-dir", type=Path, default=EXPERIMENTS_DIR / "mf_visualize", help="visualisation run directory")
ARGS = parse_script_args(_parser)

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from plotting_utils import MAIN_LAYOUT, MONOMER_COLORS, monomer_cmap_norm, load_visualisation_frames


# ======================================================================================================
# Figure setup (as in plot_xing_data_main_figures.py)
# ======================================================================================================
fontsize = MAIN_LAYOUT.apply().fontsize

# same settings as the video in visualise_run.ipynb
frame_stride = 1           # animate every n-th frame
frame_max = 1000           # maximum number of animated frames, None for all
max_display_length = 40
max_display_polymers = 40  # None shows all polymers
n_snapshots = 10
snapshot_size_px = (407, 150)
px_per_inch = 96            # CSS/Inkscape pixel

colors = MONOMER_COLORS  # empty, GTP, GDP, capper
cmap, norm = monomer_cmap_norm(colors)


def make_filament_figure(frame_array, figsize):
    """Filament assembly only, legend without frame and no time box. Returns (fig, update)."""
    fig, ax = plt.subplots(figsize=figsize, layout='constrained')
    image = ax.matshow(frame_array[0], cmap=cmap, norm=norm, aspect='auto')
    ax.set_xlim((-0.5, max_display_length))
    ax.set_ylim((max_display_polymers or frame_array.shape[1], -0.5))
    ax.set_ylabel('Polymer index')
    ax.set_xlabel('Monomer index')
    ax.xaxis.set_tick_params(which='both', top=False, bottom=True, labelbottom=True, labeltop=False)
    ax.legend(
        handles=[
            Line2D([0], [0], marker='s', color=color, label=label, markerfacecolor=color, markersize=0.6 * fontsize, linestyle='')
            for color, label in zip(colors[1:], ['GTP', 'GDP', 'Capper'])
        ],
        loc='upper right', frameon=False
    )
    return fig, lambda ii_frame: image.set_array(frame_array[ii_frame])


def main():
    ARGS.outdir.mkdir(parents=True, exist_ok=True)
    frame_array = load_visualisation_frames(ARGS.run_dir / 'visualisation.txt')

    frames = np.arange(0, len(frame_array), frame_stride)
    if frame_max is not None:
        frames = frames[:frame_max]
    snapshot_frames = frames[np.round(np.linspace(0, len(frames) - 1, n_snapshots + 1)).astype(int)]

    fig, update = make_filament_figure(frame_array, np.array(snapshot_size_px) / px_per_inch)
    for ii_snap, ii_frame in enumerate(snapshot_frames):
        update(ii_frame)
        path = ARGS.outdir / f'cgc_visualisation_{ii_snap:02d}of{n_snapshots}.pdf'
        # no bbox_inches='tight', so the page keeps exactly snapshot_size_px
        fig.savefig(path, format='pdf', dpi=300)
        print(f"wrote {path} (frame {ii_frame})")
    plt.close(fig)


if __name__ == "__main__":
    main()
