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
import argparse
import sys
from pathlib import Path

NOTEBOOK_DIR = Path(__file__).resolve().parent
EXPERIMENTS_DIR = NOTEBOOK_DIR.parent / "experiments"

# prettyfig has to be loaded before matplotlib.pyplot is imported
_parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
_parser.add_argument("--run-dir", type=Path, default=EXPERIMENTS_DIR / "mf_visualize", help="visualisation run directory")
_parser.add_argument("--outdir", type=Path, default=NOTEBOOK_DIR / "main_figures", help="output directory")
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
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D


# ======================================================================================================
# Figure setup (as in plot_xing_data_main_figures.py)
# ======================================================================================================
fontsize = 9
plt.rcParams.update({'font.size': fontsize})

# same settings as the video in visualise_run.ipynb
frame_stride = 1           # animate every n-th frame
frame_max = 1000           # maximum number of animated frames, None for all
max_display_length = 40
max_display_polymers = 40  # None shows all polymers
n_snapshots = 10
snapshot_size_px = (407, 150)
px_per_inch = 96            # CSS/Inkscape pixel

colors = ['w', '#359398', '#92bfbf', '#debb2a']  # empty, GTP, GDP, capper
cmap = ListedColormap(colors)
norm = BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5], cmap.N)


def load_frames(vis_file: Path):
    """Returns frame_array[frame, polymer, monomer] in {-1 (empty), 0 GTP, 1 GDP, 2 capper} (as CGCVisualiser.load_frames)."""
    with open(vis_file, 'r') as f:
        raw_frames = f.read().split('TIME:')[1:]

    ragged_frames = []
    for raw_frame in raw_frames:
        lines = raw_frame.strip('\n').split('\n')[1:]  # first line holds the time
        ragged_frames.append([np.asarray(line.split(), dtype=np.int32) for line in lines if line.strip()])

    max_poly = max(len(frame) for frame in ragged_frames)
    max_len = max((len(polymer) for frame in ragged_frames for polymer in frame), default=0)
    frame_array = np.full((len(ragged_frames), max_poly, max_len), -1, dtype=np.int8)
    for ii_frame, frame in enumerate(ragged_frames):
        for ii_poly, polymer in enumerate(frame):
            frame_array[ii_frame, ii_poly, :len(polymer)] = polymer
    return frame_array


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
    frame_array = load_frames(ARGS.run_dir / 'visualisation.txt')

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
