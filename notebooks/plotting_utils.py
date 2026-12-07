"""Helpers shared by the paper plotting scripts and notebooks in ``notebooks/``, used as

    import plotting_utils as bs_putils

Import order matters for the LaTeX style: ``prettyfig.py`` switches matplotlib to the pgf backend, which has to happen
before ``matplotlib.pyplot`` is imported. This module never imports pyplot at import time, so

    import plotting_utils as bs_putils
    bs_putils.FigureStyle.activate(prettyfig=True)          # or False
    import matplotlib.pyplot as plt

works in notebooks, and scripts do the same through ``bs_putils.FigureStyle.parse_script_args`` (``--no-prettyfig`` / ``--font``).

Contents (functions are grouped as staticmethods of a class per topic):
    LocalSettings      local_settings.json in the repository root: data directories and the TeX installation
    Paths              REPO_DIR, NOTEBOOK_DIR, EXPERIMENTS_DIR, RAW_DATA_DIR, EXPERIMENTAL_DATA_DIR, FIGURES_DIR, figure_dir,
                       raw_mirror, raw_file, raw_run_dir
    FigureStyle        activate (prettyfig or plain), script_argparser, parse_script_args, save_figure, log_fraction_ticks
    layout constants   FigureLayout, MAIN_LAYOUT, SI_LAYOUT, FigColors, fig_colors, FTSZ_CONCENTRATION
    experiments        FluorescenceData, RecoveryData, ExperimentData (data classes);
                       ExperimentLoaders (load_datasets, load_lifetime_distribution, load_dunajova_*),
                       FluorescenceTraces (load, gompertz_function, replicate_columns)
    SimulationLoaders  load_evaluations_with_fallback, load_results_from_dir (multitarget sweeps),
                       load_param_scan_evaluations, load_param_scan_results, calc_lifetime_histogram
    CGCVisualiser      visualisation runs: read_frames, load_frames, load_steps, MONOMER_COLORS, monomer_cmap_norm, ...
    MainFigureData     the record of the main-figure panels (data) and plot_and_record, record_axis_style, draw_panel, ...
    Legends            entry, handles, headed_columns, collapse_headers
"""
import argparse
import json
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl  # not pyplot, see the module docstring


# ======================================================================================================
# Paths
# ======================================================================================================
@dataclass(frozen=True)
class LocalSettings:
    """Machine-specific settings from ``local_settings.json`` in the repository root (missing file or key: default).

    Relative paths are relative to the repository root; ``~`` is expanded.
        experiments_dir        run directories (cgc_input.json, extra_parameters.json, evaluations/), default "experiments"
        raw_data_dir           mirror of experiments_dir with the raw .bin files of runs that do not keep them locally,
                               default "experiments" (no separate mirror)
        experimental_data_dir  lab measurements, default "experimental_data"
        figures_dir            output of the figure scripts and notebooks, one sub-directory per figure, default "figures"
        texlive_bin            directory with lualatex, put first on PATH by the prettyfig set-up only, default "/usr/bin"
        texmfvar, texmfconfig  TEXMFVAR / TEXMFCONFIG for that installation, default null (not set)
    """
    experiments_dir: str = "experiments"
    raw_data_dir: str = "experiments"
    experimental_data_dir: str = "experimental_data"
    figures_dir: str = "figures"
    texlive_bin: str = "/usr/bin"
    texmfvar: str | None = None
    texmfconfig: str | None = None

    FILE_NAME = "local_settings.json"

    @classmethod
    def load(cls, repo_dir: Path) -> "LocalSettings":
        path = Path(repo_dir) / cls.FILE_NAME
        if not path.exists():
            return cls()
        values = json.loads(path.read_text())
        known = set(cls.__dataclass_fields__)
        unknown = sorted(set(values) - known)
        if unknown:
            raise KeyError(f"{path}: unknown setting(s) {unknown}; allowed: {sorted(known)}")
        return cls(**values)

    @staticmethod
    def resolve(repo_dir: Path, path: str) -> Path:
        path = Path(path).expanduser()
        return path if path.is_absolute() else Path(repo_dir) / path


class Paths:
    """Directories of the repository and of the simulation and experimental data (see LocalSettings)."""

    NOTEBOOK_DIR = Path(__file__).resolve().parent
    REPO_DIR = NOTEBOOK_DIR.parent
    SETTINGS = LocalSettings.load(REPO_DIR)
    EXPERIMENTS_DIR = LocalSettings.resolve(REPO_DIR, SETTINGS.experiments_dir)
    # raw .bin files that are not kept next to the evaluations live in this mirror (same layout as EXPERIMENTS_DIR)
    RAW_DATA_DIR = LocalSettings.resolve(REPO_DIR, SETTINGS.raw_data_dir)
    EXPERIMENTAL_DATA_DIR = LocalSettings.resolve(REPO_DIR, SETTINGS.experimental_data_dir)
    # same layout as the figures/ folder of the deposited data: figures/<figure>/ (e.g. fig5, sifig_optimisation)
    FIGURES_DIR = LocalSettings.resolve(REPO_DIR, SETTINGS.figures_dir)

    @staticmethod
    def figure_dir(*parts: str) -> Path:
        """FIGURES_DIR/<parts...>, created if missing. Scripts use the figure name (``figure_dir("fig5")``),
        notebooks ``figure_dir("notebooks", "<notebook name>")``."""
        path = Paths.FIGURES_DIR.joinpath(*parts)
        path.mkdir(parents=True, exist_ok=True)
        return path

    @staticmethod
    def raw_mirror(run_dir: Path) -> Path:
        """The copy of a run directory below EXPERIMENTS_DIR in RAW_DATA_DIR."""
        run_dir = Path(run_dir)
        try:
            relative = run_dir.resolve().relative_to(Paths.EXPERIMENTS_DIR.resolve())
        except ValueError:  # not below EXPERIMENTS_DIR: match on the last "experiments" component
            relative = str(run_dir).split('experiments', 1)[-1].lstrip('/\\')
        return Paths.RAW_DATA_DIR / relative

    @staticmethod
    def raw_file(run_dir: Path, name: str) -> Path:
        """A raw output file of a run: the local one, or its copy in RAW_DATA_DIR."""
        local = Path(run_dir) / name
        if local.exists():
            return local
        return Paths.raw_mirror(run_dir) / name

    @staticmethod
    def raw_run_dir(run_dir: Path) -> Path:
        """Directory that holds the raw .bin files: the run itself, or its copy in RAW_DATA_DIR."""
        run_dir = Path(run_dir)
        if (run_dir / "gillespie_lengths.bin").exists():
            return run_dir
        return Paths.raw_mirror(run_dir)


# ======================================================================================================
# Figure style and layout: prettyfig (LaTeX/pgf) or plain matplotlib
# ======================================================================================================
class FigureStyle:
    """Activate prettyfig or plain matplotlib (before pyplot is imported), shared script options, saving and ticks."""

    DEFAULT_FONT = "Arial"
    export_data_dir = None  # set by --export-data: save_figure then also writes the plotted data (PlottedData)
    EXPORT_NEXT_TO_FIGURES = Path("<outdir>")  # --export-data without DIR
    figure_name = None  # set before importing a script whose parser is shared (plot_sifig_observables -> main figures)

    @staticmethod
    def activate(prettyfig: bool, font: str = DEFAULT_FONT, headless: bool = False):  # class-body name at definition time
        """Call before importing matplotlib.pyplot.
        prettyfig=True loads the LaTeX/pgf set-up of prettyfig.py; otherwise matplotlib keeps its defaults, and with
        headless=True (scripts) the non-interactive Agg backend is selected."""
        if prettyfig:
            FigureStyle.use_texlive(Paths.SETTINGS)
            if str(Paths.NOTEBOOK_DIR) not in sys.path:
                sys.path.insert(0, str(Paths.NOTEBOOK_DIR))
            from prettyfig import load_pretty_figure_setup
            load_pretty_figure_setup(font=font)
        elif headless:
            mpl.use("Agg")

    @staticmethod
    def use_texlive(settings: LocalSettings):
        """Put settings.texlive_bin first on PATH and set TEXMFVAR / TEXMFCONFIG if given (prettyfig only)."""
        import os
        texlive_bin = str(Path(settings.texlive_bin).expanduser())
        if os.environ.get("PATH", "").split(os.pathsep)[0] != texlive_bin:
            os.environ["PATH"] = texlive_bin + os.pathsep + os.environ.get("PATH", "")
        for variable, value in (("TEXMFVAR", settings.texmfvar), ("TEXMFCONFIG", settings.texmfconfig)):
            if value:
                os.environ[variable] = str(Path(value).expanduser())

    @staticmethod
    def script_argparser(description: str, outdir: Path = None, prettyfig: bool = True) -> argparse.ArgumentParser:
        """Argument parser with the options every paper script shares: --outdir (if a default is given) and,
        with prettyfig=True, --no-prettyfig / --font. Add script-specific options, then call parse_script_args."""
        parser = argparse.ArgumentParser(description=description)
        if outdir is not None:
            parser.add_argument("--outdir", type=Path, default=outdir, help="output directory")
        if prettyfig:
            parser.add_argument("--no-prettyfig", action="store_true", help="skip the LaTeX/pgf set-up of prettyfig.py")
            parser.add_argument("--font", default=FigureStyle.DEFAULT_FONT, help=f"font passed to prettyfig (default: {FigureStyle.DEFAULT_FONT})")
        parser.add_argument("--export-data", type=Path, nargs="?", const=FigureStyle.EXPORT_NEXT_TO_FIGURES, default=None, metavar="DIR",
                            help="also write the data of every saved figure to DIR/<figure name>.csv (source data); "
                                 "without DIR next to the figures (--outdir)")
        return parser

    @staticmethod
    def parse_script_args(parser: argparse.ArgumentParser) -> argparse.Namespace:
        """Parse the command line and activate the figure style (before pyplot is imported)."""
        args = parser.parse_args()
        if getattr(args, "export_data", None) is not None:
            if args.export_data == FigureStyle.EXPORT_NEXT_TO_FIGURES:
                if getattr(args, "outdir", None) is None:
                    parser.error("--export-data without DIR needs --outdir")
                args.export_data = args.outdir
            FigureStyle.export_data_dir = Path(args.export_data)
            FigureStyle.export_data_dir.mkdir(parents=True, exist_ok=True)
        use_prettyfig = hasattr(args, "no_prettyfig") and not args.no_prettyfig
        FigureStyle.activate(use_prettyfig, font=getattr(args, "font", FigureStyle.DEFAULT_FONT), headless=True)
        return args

    @staticmethod
    def save_figure(fig, path: Path, close: bool = True, **savefig_kwargs):
        """fig.savefig(path) with dpi=300 and bbox_inches='tight' unless given, then close the figure."""
        savefig_kwargs.setdefault('dpi', 300)
        savefig_kwargs.setdefault('bbox_inches', 'tight')
        fig.savefig(path, **savefig_kwargs)
        if FigureStyle.export_data_dir is not None:
            PlottedData.write(fig, FigureStyle.export_data_dir / f"{Path(path).stem}.csv")
        if close:
            import matplotlib.pyplot as plt
            plt.close(fig)
        print(f"wrote {path}")

    @staticmethod
    def log_fraction_ticks(zero_xpos):
        """Ticks at powers of two from zero_xpos to 1, labelled "0", "1/2^n", ..., "1"."""
        xticks = 2**np.arange(np.round(np.log2(zero_xpos), 0), 1)
        xticklabels = [f"1/{int(1/x)}" for x in xticks]
        xticklabels = ["0"] + xticklabels[1:-1] + ["1"]
        return xticks, xticklabels


class PlottedData:
    """Source data of a figure: every line, marker set, error bar, band, bar and image of every axis, as plotted.

    write(fig, path) gives one long-format CSV with the columns
    axis, axis_title, xlabel, ylabel, artist, series, label, color, x, y, y_low, y_high, x_low, x_high, value:
    one row per data point. artist is line, points (scatter; value = colour value), errorbar (y_low/y_high or
    x_low/x_high), band (fill_between: y_low/y_high), bar (y = height, x_low/x_high = bar edges, y_low = bottom)
    or reference (lines not in data coordinates, e.g. axhline); legend rows give the label of each legend colour.
    Images go to <path stem>_axis<i>_image<j>.csv.
    Legend-only artists without data are skipped.
    """

    COLUMNS = ["axis", "axis_title", "xlabel", "ylabel", "artist", "series", "label", "color",
               "x", "y", "y_low", "y_high", "x_low", "x_high", "value"]

    @staticmethod
    def _label(artist):
        label = artist.get_label()
        return "" if label is None or str(label).startswith("_") else str(label)

    @staticmethod
    def _color(color):
        try:
            if isinstance(color, str):
                return mpl.colors.to_hex(color, keep_alpha=True)
            color = np.asarray(color)
            if color.ndim == 2:
                color = color[0] if len(color) else None
            return mpl.colors.to_hex(color, keep_alpha=True) if color is not None else ""
        except (ValueError, TypeError):
            return ""

    @staticmethod
    def _band(path):
        """y_low/y_high of a fill_between polygon (start, y1 forward, y2 backward, close); None if not that shape."""
        verts = np.asarray(path.vertices, dtype=float)
        n = (len(verts) - 3) // 2
        if n < 1:
            return None
        forward, backward = verts[1:n + 1], verts[n + 2:2 * n + 2][::-1]
        if len(backward) != n or not np.allclose(forward[:, 0], backward[:, 0]):
            return None
        return forward[:, 0], forward[:, 1], backward[:, 1]

    @staticmethod
    def rows(fig):
        from matplotlib.collections import LineCollection, PathCollection, PolyCollection
        from matplotlib.container import BarContainer, ErrorbarContainer
        rows, images = [], []
        for i, ax in enumerate(fig.axes):
            base = dict(axis=i, axis_title=ax.get_title(), xlabel=ax.get_xlabel(), ylabel=ax.get_ylabel())
            series = 0
            container_labels = {}  # errorbar(label=...) labels the container, not its line and bars
            for container in ax.containers:
                if isinstance(container, ErrorbarContainer) and PlottedData._label(container):
                    data_line, caplines, barlines = container.lines
                    for artist in [data_line, *caplines, *barlines]:
                        if artist is not None:
                            container_labels[id(artist)] = PlottedData._label(container)

            def add(artist_type, label, color, **columns):
                nonlocal series
                length = max(len(np.atleast_1d(v)) for v in columns.values())
                for k in range(length):
                    row = dict(base, artist=artist_type, series=series, label=label, color=color)
                    row.update({key: np.atleast_1d(v)[k] if len(np.atleast_1d(v)) > 1 else np.atleast_1d(v)[0]
                                for key, v in columns.items()})
                    rows.append(row)
                series += 1

            bar_patches = set()
            for container in ax.containers:
                if isinstance(container, BarContainer):
                    rects = [r for r in container.patches]
                    bar_patches.update(id(r) for r in rects)
                    if rects:
                        add("bar", PlottedData._label(container), PlottedData._color(rects[0].get_facecolor()),
                            x=[r.get_x() + r.get_width() / 2 for r in rects], y=[r.get_height() for r in rects],
                            x_low=[r.get_x() for r in rects], x_high=[r.get_x() + r.get_width() for r in rects],
                            y_low=[r.get_y() for r in rects])
            for line in ax.lines:
                x, y = (np.asarray(v, dtype=float) for v in line.get_data())
                if x.size == 0:
                    continue
                kind = "line" if line.get_transform().contains_branch(ax.transData) else "reference"
                if kind == "line" and line.get_linestyle() in ("None", "none", "", " "):
                    kind = "points"
                add(kind, PlottedData._label(line) or container_labels.get(id(line), ""), PlottedData._color(line.get_color()), x=x, y=y)
            for coll in ax.collections:
                label = PlottedData._label(coll) or container_labels.get(id(coll), "")
                color = PlottedData._color(coll.get_facecolor() if len(coll.get_facecolor()) else coll.get_edgecolor())
                if isinstance(coll, LineCollection):  # error bars
                    segments = [np.asarray(s, dtype=float) for s in coll.get_segments() if len(s) == 2]
                    if not segments:
                        continue
                    vertical = all(np.isclose(s[0, 0], s[1, 0]) for s in segments)
                    if vertical:
                        add("errorbar", label, PlottedData._color(coll.get_edgecolor()), x=[s[0, 0] for s in segments],
                            y_low=[s[:, 1].min() for s in segments], y_high=[s[:, 1].max() for s in segments])
                    else:
                        add("errorbar", label, PlottedData._color(coll.get_edgecolor()), y=[s[0, 1] for s in segments],
                            x_low=[s[:, 0].min() for s in segments], x_high=[s[:, 0].max() for s in segments])
                elif isinstance(coll, PathCollection):  # scatter
                    offsets = np.asarray(coll.get_offsets(), dtype=float)
                    if offsets.size == 0:
                        continue
                    values = coll.get_array()
                    columns = dict(x=offsets[:, 0], y=offsets[:, 1])
                    if values is not None and len(values) == len(offsets):
                        columns["value"] = np.asarray(values, dtype=float)
                    add("points", label, color, **columns)
                elif isinstance(coll, PolyCollection):  # fill_between bands
                    for path in coll.get_paths():
                        band = PlottedData._band(path)
                        if band is not None:
                            add("band", label, color, x=band[0], y_low=band[1], y_high=band[2])
            for j, image in enumerate(ax.images):
                images.append((i, j, np.asarray(image.get_array()), image.get_extent()))
            if ax.get_legend() is not None:
                PlottedData._legend_rows(rows, ax.get_legend(), base)
        for legend in fig.legends:
            PlottedData._legend_rows(rows, legend, dict(axis="figure", axis_title="", xlabel="", ylabel=""))
        return rows, images

    @staticmethod
    def _legend_rows(rows, legend, base):
        """One row per legend entry (artist legend): which label belongs to which colour."""
        for handle, text in zip(legend.legend_handles, legend.get_texts()):
            color = ""
            for getter in ("get_color", "get_facecolor", "get_edgecolor"):
                if handle is not None and hasattr(handle, getter):
                    color = PlottedData._color(getattr(handle, getter)())
                    if color:
                        break
            rows.append(dict(base, artist="legend", series="", label=text.get_text(), color=color))

    @staticmethod
    def write(fig, path: Path):
        import pandas as pd
        path = Path(path)
        rows, images = PlottedData.rows(fig)
        pd.DataFrame(rows, columns=PlottedData.COLUMNS).to_csv(path, index=False)
        for i, j, array, extent in images:
            image_path = path.with_name(f"{path.stem}_axis{i}_image{j}.csv")
            header = f"image of axis {i}, extent (left, right, bottom, top) = {tuple(float(e) for e in extent)}"
            np.savetxt(image_path, array.reshape(array.shape[0], -1), delimiter=",", header=header)
        print(f"wrote {path}")


A4_WIDTH = 8.26  # inches, 21 cm


@dataclass(frozen=True)
class FigureLayout:
    """Font size and widths of a group of figures; apply() sets the font size in rcParams."""
    fontsize: float
    page_width: float  # inches
    linewidth: float
    exp_markersize: float = 4

    def apply(self) -> "FigureLayout":
        mpl.rcParams.update({'font.size': self.fontsize})
        return self


MAIN_LAYOUT = FigureLayout(fontsize=9, page_width=A4_WIDTH*0.95, linewidth=1)  # Fig. 5 (plot_xing_data)
SI_LAYOUT = FigureLayout(fontsize=10, page_width=A4_WIDTH, linewidth=2)  # SI figures and analysis notebooks


@dataclass(frozen=True)
class FigColors:
    slmawt_darkblue: str = "#227c7c"
    slmar73_yellow: str = "#d5ac4b"
    ftszl272e_red: str = "#CB465A"


fig_colors = FigColors()


# ======================================================================================================
# Experimental data
# ======================================================================================================
FTSZ_CONCENTRATION = 1.25  # muM, FtsZ in the experiments; regulator fraction = concentration / FTSZ_CONCENTRATION


class FluorescenceData:
    """fluorescence_decrease_*.csv (intensities = 1 - decrease) or intensities_*.csv; column 0 is the concentration,
    one column per replicate after it."""

    def __init__(self, data_path: Path):
        self.data_path = Path(data_path)
        self.intensities = None
        self.concentrations = None

    def load(self):
        try:
            fluorescence_data = np.loadtxt(self.data_path, delimiter=';')
        except ValueError:
            fluorescence_data = np.loadtxt(self.data_path, delimiter=',', skiprows=1)

        if 'fluorescence_decrease' in self.data_path.name:
            self.intensities = 1 - fluorescence_data[:, 1:]
        elif 'intensities' in self.data_path.name:
            self.intensities = fluorescence_data[:, 1:]
        else:
            raise ValueError(
                f"Unknown fluorescence data file: {self.data_path.name}."
                "Should be either named 'fluorescence_decrease' or 'intensities'."
            )
        self.concentrations = fluorescence_data[:, 0]
        self.mean_intensity = np.mean(self.intensities, axis=1)


class RecoveryData:
    """half_recovery_times_*.csv: column 0 is the concentration, one column per replicate after it (seconds)."""

    def __init__(self, data_path: Path):
        self.data_path = Path(data_path)
        self.recovery_times = None
        self.concentrations = None

    def load(self):
        recovery_data = np.loadtxt(self.data_path, delimiter=';')
        self.recovery_times = recovery_data[:, 1:]
        self.concentrations = recovery_data[:, 0]
        self.mean_recovery_times = np.mean(self.recovery_times, axis=1)


class ExperimentData:
    def __init__(self, fluorescence_data_path: Path, recovery_data_path: Path, label: str, plot_params: dict = None):
        self.fluorescence_data = FluorescenceData(fluorescence_data_path)
        self.recovery_data = RecoveryData(recovery_data_path)
        self.label = label
        self.plot_params = plot_params if plot_params is not None else {}
        self.fluorescence_data.load()
        self.recovery_data.load()

    @staticmethod
    def normalise(data: np.ndarray, target_data: np.ndarray, subtract_min: bool) -> np.ndarray:
        shift = np.min(target_data) if subtract_min else 0
        offset = np.max(target_data) - (np.min(target_data) if subtract_min else 0)
        return (data - shift) / offset


class ExperimentLoaders:
    """Loaders of the experimental data in experimental_data/."""

    @staticmethod
    def load_datasets(experimental_directory: Path = None) -> list[ExperimentData]:
        """The three datasets of Fig. 5: SlmA R73D + DNA, FtsZ L272E, SlmA wt + DNA (in this order)."""
        experimental_directory = experimental_directory or Paths.EXPERIMENTAL_DATA_DIR
        return [
            ExperimentData(
                experimental_directory / 'fluorescence_decrease_SlmAR73DPlusDNA_fitted.csv',
                experimental_directory / 'half_recovery_times_SlmA_R73D_DNA.csv',
                label='SlmA R73D + DNA', plot_params={'color': fig_colors.slmar73_yellow}
            ),
            ExperimentData(
                experimental_directory / 'fluorescence_decrease_L272E_fitted.csv',
                experimental_directory / 'half_recovery_times_FtsZ_L272E.csv',
                label='FtsZ L272E', plot_params={'color': fig_colors.ftszl272e_red}
            ),
            ExperimentData(
                experimental_directory / 'fluorescence_decrease_SlmAWTPlusDNA_fitted.csv',
                experimental_directory / 'half_recovery_times_SlmA_wt_DNA.csv',
                label='SlmA wt + DNA', plot_params={'color': fig_colors.slmawt_darkblue}
            ),
        ]

    @staticmethod
    def load_lifetime_distribution(drop_zero_bins: bool = False, path: Path = None):
        """Experimental monomer lifetimes (lifetime_probabilities_rad6.csv) -> (bin_centers, probabilities, bins).
        probabilities are not normalised (the notebooks normalise them differently); bins are the centers - 0.25
        plus one closing edge."""
        lifetime_dist = pd.read_csv(path or Paths.EXPERIMENTAL_DATA_DIR / 'lifetime_probabilities_rad6.csv')
        probabilities = lifetime_dist['count'].values
        lifetime_bin_centers = lifetime_dist['TRACK_DURATION'].values
        if drop_zero_bins:
            bin_selector = lifetime_bin_centers > 0
            lifetime_bin_centers = lifetime_bin_centers[bin_selector]
            probabilities = probabilities[bin_selector]
        lifetime_bins = lifetime_bin_centers - 0.25
        lifetime_bins = np.append(lifetime_bins, lifetime_bins[-1] + 1)
        return lifetime_bin_centers, probabilities, lifetime_bins

    @staticmethod
    def load_dunajova_velocities(path: Path = None) -> pd.DataFrame:
        """Treadmilling velocities of Dunajova et al., long format with columns concentration [muM], velocity [nm/s]."""
        velocities_df = pd.read_csv(
            path or Paths.EXPERIMENTAL_DATA_DIR / 'dunajova_velocities.csv', skiprows=2, delimiter=';', comment='#'
        )
        velocities_df = velocities_df.melt(var_name='concentration', value_name='velocity')
        velocities_df['concentration'] = velocities_df['concentration'].str.replace(',', '.').astype(float)
        velocities_df['velocity'] = velocities_df['velocity'].str.replace(',', '.').astype(float)
        return velocities_df.dropna()

    @staticmethod
    def load_dunajova_recovery_times(path: Path = None) -> pd.DataFrame:
        """Half recovery times of Dunajova et al., columns concentration [muM], halfway_recovery_time [s]."""
        recovery_times_df = pd.read_csv(
            path or Paths.EXPERIMENTAL_DATA_DIR / 'dunajova_recovery_times.csv', delimiter=';', header=0, comment='#'
        )
        recovery_times_df = recovery_times_df.rename(columns={
            'FtsZ WT concentration[µM]': 'concentration',
            'FtsZ halftime recovery [s]': 'halfway_recovery_time'
        })
        recovery_times_df['concentration'] = recovery_times_df['concentration'].str.replace(',', '.').astype(float)
        recovery_times_df['halfway_recovery_time'] = recovery_times_df['halfway_recovery_time'].str.replace(',', '.').astype(float)
        return recovery_times_df


class FluorescenceTraces:
    """Fluorescence-vs-time traces of experimental_data/<dataset>/ and their fit model."""

    @staticmethod
    def load(data_dir: Path):
        """experimental_data/<dataset>/fluorescence_vs_time_<conc>.csv -> (data_df, has_background).
        data_df has one row per concentration with the trace DataFrame (columns time_sec, replicate_1, ...) in 'trace_df'."""
        data_dir = Path(data_dir)
        fluorescence_files = sorted(data_dir.glob("fluorescence_vs_time_*.csv"))
        if not fluorescence_files:
            raise FileNotFoundError(f"No fluorescence CSV files found in {data_dir}")

        # translation table for the concentration values based on the file names
        concentrations = FTSZ_CONCENTRATION * 2. ** (-np.arange(len(fluorescence_files)))
        concentration_dict = {str(np.round(c*1000).astype(int)).zfill(4): float(c) for c in concentrations}

        rows = []
        for file_path in fluorescence_files:
            concentration = file_path.stem.replace("fluorescence_vs_time_", "")
            df = pd.read_csv(file_path, sep=";")
            rename_dict = {df.columns[0]: "time_sec"}
            rename_dict.update({df.columns[ii]: f"replicate_{ii}" for ii in range(1, len(df.columns))})
            rows.append({
                'concentration': concentration_dict.get(concentration[:4], None) or float(concentration),
                'path': file_path,
                'file_name': file_path.name,
                'conc_label': concentration,
                'trace_df': df.rename(columns=rename_dict),
            })
        has_background = json.loads((data_dir / "has_background.json").read_text())
        return pd.DataFrame(rows), has_background

    @staticmethod
    def gompertz_function(x, limit, mult, scale):
        return limit + mult * np.exp(-np.exp(-x / scale))

    @staticmethod
    def replicate_columns(df: pd.DataFrame) -> list[str]:
        return [column for column in df.columns if column != "time_sec"]


# ======================================================================================================
# Simulation data
# ======================================================================================================
class SimulationLoaders:
    """Loaders of simulation runs in EXPERIMENTS_DIR (evaluations; raw .bin files local or in RAW_DATA_DIR)."""

    @staticmethod
    def load_evaluations_with_fallback(subdir: Path) -> dict:
        """CGCAnalysisUtilities.load_evaluations of a run, retried on its RAW_DATA_DIR copy (raw .bin files) if that fails."""
        from capped_filaments.cgc_interface import CGCAnalysisUtilities
        try:
            results_dict = CGCAnalysisUtilities.load_evaluations(subdir, verbose=False)
        except Exception:
            results_dict = {}
        if len(results_dict) == 0:
            try:
                results_dict = CGCAnalysisUtilities.load_evaluations(Paths.raw_mirror(subdir), verbose=False)
            except Exception:
                print(f"Error loading evaluations for {subdir} (also not found in {Paths.RAW_DATA_DIR}).")
                results_dict = {}
        return results_dict

    @staticmethod
    def load_results_from_dir(dir_path: Path, results_list: list, label: str = None):
        """Append one dict per <dir_path>/nc_* run to results_list: the cgc_input.json parameters (+ dirpath, run_index,
        capping/splitting multipliers from extra_parameters.json) and its evaluations. Runs without evaluations are kept
        with finished=False."""
        from capped_filaments.cgc_interface import MultiFilamentParameters
        dir_path = Path(dir_path)
        for ii_dir, subdir in enumerate(sorted(dir_path.glob('nc_*'))[::-1]):
            with open(subdir / "cgc_input.json", "r") as f:
                params = MultiFilamentParameters(**json.load(f))

            params_dict = params.to_dict()
            params_dict['dirpath'] = str(subdir)
            params_dict['run_index'] = ii_dir

            if 'splitting_rate' in params_dict:
                params_dict['raw_splitting_rate'] = params_dict['splitting_rate']
                extra_params_file = subdir / 'extra_parameters.json'
                if not extra_params_file.exists():
                    continue
                with open(extra_params_file, 'r') as f:
                    extra_params = json.load(f)
                if 'splitting_multiplier' in extra_params:
                    params_dict['splitting_multiplier'] = extra_params['splitting_multiplier']

            if 'caprate' in dir_path.name:
                with open(subdir / 'extra_parameters.json', 'r') as f:
                    params_dict['capping_multiplier'] = json.load(f)['capping_multiplier']

            results_dict = SimulationLoaders.load_evaluations_with_fallback(subdir)
            if label:
                results_dict['label'] = label

            if len(results_dict) <= 1:
                print(f"Skipping {subdir} due to missing evaluations.")
                params_dict['finished'] = False
                if label:
                    params_dict['label'] = label
                results_list.append(params_dict)
                continue

            results_dict.update(params_dict)
            results_dict['finished'] = True
            results_list.append(results_dict)

    @staticmethod
    def load_param_scan_evaluations(results_dir: Path) -> dict:
        """Evaluations of a parameter-scan run (statistics, distributions, effective rates, FRAP) plus the mean
        fluorescence of the last 50000 frames of gillespie_frap.bin (local or RAW_DATA_DIR). Empty dict without evaluations/."""
        results_dir = Path(results_dir)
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

        from capped_filaments import io as cgc_io
        results['mean_fluorescence'] = np.mean(cgc_io.read_entries(Paths.raw_file(results_dir, "gillespie_frap.bin"), -50000, None))
        return results

    @staticmethod
    def load_param_scan_results(experiment_path: Path, sort_by: list[str], min_addition_rate: float = 1e-1) -> pd.DataFrame:
        """One row per <experiment_path>/ron* run (parameters + load_param_scan_evaluations), skipping runs with
        addition_rate <= min_addition_rate or without evaluations, sorted by sort_by."""
        from capped_filaments.cgc_interface import MultiFilamentParameters
        results_list: list[dict] = []
        for ii_dir, subdir in enumerate(sorted(Path(experiment_path).glob('ron*'))[::-1]):
            with open(subdir / "cgc_input.json", "r") as f:
                params = MultiFilamentParameters(**json.load(f))
            if params.addition_rate <= min_addition_rate:
                print(f"Skipping {subdir} due to low addition rate ({params.addition_rate}).")
                continue

            params_dict = params.to_dict()
            params_dict['dirpath'] = str(subdir)
            params_dict['run_index'] = ii_dir
            try:
                results = SimulationLoaders.load_param_scan_evaluations(subdir)
            except Exception as error:
                print(f"Error in loading evaluations for {subdir.name}: {error}")
                results = {}
            if not results:
                print(f"Skipping {subdir} due to missing evaluations.")
                continue

            results.update(params_dict)
            results_list.append(results)

        results_df = pd.DataFrame(results_list)
        results_df.sort_values(by=sort_by, inplace=True)
        results_df.reset_index(inplace=True, drop=True)
        return results_df

    @staticmethod
    def calc_lifetime_histogram(run_dir: Path, lifetime_bins: np.ndarray):
        """Density of the last 50000 monomer lifetimes of a run (local or RAW_DATA_DIR) on lifetime_bins.
        Returns (density, lifetimes, median lifetime), or (None, None, None) without a lifetime file."""
        from capped_filaments.cgc_interface import CGCAnalysis
        lifetime_path = Paths.raw_file(run_dir, "gillespie_monomer_lifetimes.bin")
        if not lifetime_path.exists():
            print(f"Lifetime file not found for {Path(run_dir).name}, skipping.")
            return None, None, None
        monomer_lifetimes = CGCAnalysis._get_timestep_mmap(lifetime_path)[-50_000:]
        density, _ = np.histogram(monomer_lifetimes, bins=lifetime_bins, density=True)
        return density, monomer_lifetimes, np.median(monomer_lifetimes)


# ======================================================================================================
# Visualisation runs (print_mode "visualise")
# ======================================================================================================
class CGCVisualiser:
    """Loads a run written with print_mode 'visualise'."""

    MONOMER_COLORS = ['w', '#359398', '#92bfbf', '#debb2a']  # empty, GTP, GDP, capper

    @staticmethod
    def monomer_cmap_norm(colors=None):
        """Colormap and norm for frame arrays with values -1 (empty), 0 GTP, 1 GDP, 2 capper (default colours MONOMER_COLORS)."""
        from matplotlib.colors import ListedColormap, BoundaryNorm
        cmap = ListedColormap(CGCVisualiser.MONOMER_COLORS if colors is None else colors)
        return cmap, BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5], cmap.N)

    @staticmethod
    def read_frames(vis_file: Path) -> np.ndarray:
        """visualisation.txt -> frame_array[frame, polymer, monomer] in {-1 (empty), 0 GTP, 1 GDP, 2 capper}."""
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

    def __init__(self, run_directory: Path, vis_file_name: str = 'visualisation.txt'):
        self.run_directory = Path(run_directory)
        self.vis_file = self.run_directory / vis_file_name

    def load_frames(self):
        """Returns (frame_times, frame_array), see load_visualisation_frames."""
        frame_array = CGCVisualiser.read_frames(self.vis_file)
        # the text file rounds times to 6 significant digits, use the binary interval times instead
        from capped_filaments import io as cgc_io
        frame_times = np.asarray(cgc_io.read_array(self.run_directory / 'gillespie_interval_times.bin'), dtype=np.float64)
        if len(frame_times) != len(frame_array):
            raise ValueError(f'{len(frame_array)} frames in {self.vis_file.name}, but {len(frame_times)} interval times.')
        return frame_times, frame_array

    def load_steps(self):
        """Returns (step_times, reactions): simulation time after each step and the index of the reaction that fired."""
        from capped_filaments import io as cgc_io
        dts = cgc_io.read_array(self.run_directory / 'gillespie_timesteps.bin')
        reactions = cgc_io.read_array(self.run_directory / 'gillespie_process.bin')
        return np.cumsum(dts, dtype=np.float64), reactions

    @staticmethod
    def window_times(step_times, reactions, frame_times, window: float, reaction_names: dict[int, str]):
        """Mean timestep and mean waiting time between events of each reaction in the window (t - window, t] before each frame.
        Returns an array of shape (n_frames, 1 + n_reactions), NaN where a reaction did not fire in the window."""
        lo = np.searchsorted(step_times, frame_times - window, side='right')
        hi = np.searchsorted(step_times, frame_times, side='right')
        duration = step_times[np.maximum(hi - 1, 0)] - step_times[np.maximum(lo - 1, 0)]

        times = np.full((len(frame_times), 1 + len(reaction_names)), np.nan)
        with np.errstate(divide='ignore', invalid='ignore'):
            times[:, 0] = duration / (hi - lo)
            for ii, reaction_index in enumerate(reaction_names):
                positions = np.flatnonzero(reactions == reaction_index)
                counts = np.searchsorted(positions, hi) - np.searchsorted(positions, lo)
                times[:, ii + 1] = np.where(counts > 0, duration / counts, np.nan)
        return times

    @staticmethod
    def filament_lengths(frame):
        lengths = np.sum(frame >= 0, axis=1)
        return lengths[lengths > 0]

    @staticmethod
    def save_animation(fig, update, frames, animated_artists, out_path: Path, fps: int = 30, overlay_artists=()):
        """Renders a video by blitting: the static parts of the figure (axes, ticks, labels) are drawn once,
        per frame only animated_artists and then overlay_artists (e.g. legends covered by an image) are redrawn.
        Writes an mp4 if ffmpeg is available, otherwise a gif (encoding is much slower). Returns the written path."""
        import matplotlib.pyplot as plt
        from PIL import Image

        redrawn = [*animated_artists, *overlay_artists]
        for artist in redrawn:
            artist.set_animated(True)
        fig.canvas.draw()
        background = fig.canvas.copy_from_bbox(fig.bbox)
        width, height = fig.canvas.get_width_height()

        def render():
            for ii_frame in frames:
                update(ii_frame)
                fig.canvas.restore_region(background)
                for artist in redrawn:
                    fig.draw_artist(artist)
                yield fig.canvas.buffer_rgba()

        ffmpeg = shutil.which(plt.rcParams['animation.ffmpeg_path'])
        if ffmpeg is not None:
            out_path = Path(out_path).with_suffix('.mp4')
            ffmpeg_cmd = [
                ffmpeg, '-y', '-loglevel', 'error',
                '-f', 'rawvideo', '-pix_fmt', 'rgba', '-s', f'{width}x{height}', '-r', str(fps), '-i', 'pipe:',
                '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', '-vcodec', 'libx264', '-pix_fmt', 'yuv420p', str(out_path)
            ]
            with subprocess.Popen(ffmpeg_cmd, stdin=subprocess.PIPE) as proc:
                for buffer in render():
                    proc.stdin.write(buffer)
            if proc.returncode != 0:
                raise RuntimeError(f'ffmpeg failed with exit code {proc.returncode}')
        else:
            print('ffmpeg not available, saving as gif instead (`conda install -c conda-forge ffmpeg` for faster mp4 output)')
            out_path = Path(out_path).with_suffix('.gif')
            images = (
                Image.frombuffer('RGBA', (width, height), bytes(buffer)).convert('RGB').quantize(colors=64)
                for buffer in render()
            )
            first_image = next(images)
            first_image.save(out_path, save_all=True, append_images=images, duration=1000 / fps, loop=0)

        for artist in redrawn:
            artist.set_animated(False)
        return out_path


# ======================================================================================================
# MainFigureData.data: record panels so that combined figures can redraw them
# The panel functions/cells (b, c, d, e) plot through plot_and_record, so every line they draw is also stored in
# MainFigureData.data. The combined figures redraw all panels from this data with draw_panel.
#
# MainFigureData.data[panel][axis] = {
#     "lines": [{"x", "y", "y_bot", "y_top"}, ...],  # y_bot/y_top only for a fill_between band
#     "colors", "linestyles", "markerstyles", "labels", "linewidths", "markersizes": one entry per line,
#     "style": {...},  # scales, limits, ticks, axis labels, title, legend, spans (see record_axis_style)
# }
# Axes are keyed by roman numerals ("I", "II", ...); a twin axis is keyed "<axis>_twin" and has style["twin_of"].
# MainFigureData.data[panel]["figure"] holds panel-level labels/legends that belong to no single axis.
# Empty it with MainFigureData.clear() (or .data.clear()), never rebind it.
# ======================================================================================================
class MainFigureData:
    """Records every line of the main-figure panels (data) so that combined figures can redraw them."""

    band_alpha = 0.25  # alpha of the fill_between bands
    data = {}

    @staticmethod
    def clear():
        """Forget all recorded panels (the dict object stays the same)."""
        MainFigureData.data.clear()

    @staticmethod
    def _axis_data(panel: str, axis: str) -> dict:
        return MainFigureData.data.setdefault(panel, {}).setdefault(axis, {
            "lines": [], "colors": [], "linestyles": [], "markerstyles": [], "labels": [],
            "linewidths": [], "markersizes": [], "style": {},
        })

    @staticmethod
    def _draw_line(ax, line, color, linestyle, marker, label, linewidth, markersize):
        if "y_bot" in line:
            ax.fill_between(line["x"], line["y_bot"], line["y_top"], color=color, alpha=MainFigureData.band_alpha, linewidth=0)
        ax.plot(
            line["x"], line["y"], color=color, linestyle=linestyle, marker=marker, label=label,
            linewidth=linewidth, markersize=markersize
        )

    @staticmethod
    def plot_and_record(
        ax, panel: str, axis: str, x, y, y_bot=None, y_top=None, color=None, linestyle='-',
        marker=None, label=None, linewidth=MAIN_LAYOUT.linewidth, markersize=None
    ):
        """Plot a line (with a fill_between band if y_bot/y_top are given) and store it in MainFigureData.data."""
        line = {"x": np.array(x, dtype=float), "y": np.array(y, dtype=float)}
        if y_bot is not None or y_top is not None:
            line["y_bot"] = np.array(y_bot, dtype=float)
            line["y_top"] = np.array(y_top, dtype=float)
        if color is not None:
            color = mpl.colors.to_hex(color, keep_alpha=True)  # e.g. colormap RGBA tuples -> plain string
        MainFigureData._draw_line(ax, line, color, linestyle, marker, label, linewidth, markersize)

        ax_data = MainFigureData._axis_data(panel, axis)
        ax_data["lines"].append(line)
        ax_data["colors"].append(color)
        ax_data["linestyles"].append(linestyle)
        ax_data["markerstyles"].append(marker)
        ax_data["labels"].append(label)
        ax_data["linewidths"].append(linewidth)
        ax_data["markersizes"].append(markersize)

    @staticmethod
    def record_axis_style(panel: str, axis: str, ax, twin_of: str = None, **extra):
        """Store the final look of ax (call it once the axis is finished). extra overrides/extends the
        recorded keys, e.g. legend={"entries": [...], "kwargs": {...}}, spans=[{"xmin", "xmax", "color"}],
        title_pad=2."""
        from matplotlib.ticker import FixedLocator
        style = {
            "twin_of": twin_of,
            "title": ax.get_title(), "title_fontsize": ax.title.get_fontsize(),
            "spines": {name: spine.get_visible() for name, spine in ax.spines.items()},
        }
        # a twin axis shares x with its parent, so only its y-axis is recorded
        for name in (["y"] if twin_of else ["x", "y"]):
            axis_obj = getattr(ax, f"{name}axis")
            style[f"{name}scale"] = axis_obj.get_scale()
            style[f"{name}lim"] = getattr(ax, f"get_{name}lim")()
            style[f"{name}label"] = axis_obj.label.get_text()
            style[f"{name}label_color"] = axis_obj.label.get_color()
            locator, formatter = axis_obj.get_major_locator(), axis_obj.get_major_formatter()
            if isinstance(locator, FixedLocator):  # ticks set explicitly with set_xticks/set_yticks
                style[f"{name}ticks"] = np.array(locator.locs)
                style[f"{name}ticklabels"] = list(formatter.format_ticks(locator.locs))
            style[f"{name}tick_params"] = {which: axis_obj.get_tick_params(which=which) for which in ("major", "minor")}
        style.update(extra)
        MainFigureData._axis_data(panel, axis)["style"] = style

    @staticmethod
    def apply_axis_style(ax, style: dict):
        for span in style.get("spans", []):
            ax.axvspan(span["xmin"], span["xmax"], color=span["color"], linewidth=0, zorder=0)
        for name in (["y"] if style["twin_of"] else ["x", "y"]):
            getattr(ax, f"set_{name}scale")(style[f"{name}scale"])
            if f"{name}ticks" in style:
                getattr(ax, f"set_{name}ticks")(style[f"{name}ticks"], labels=style[f"{name}ticklabels"])
            for which, params in style[f"{name}tick_params"].items():
                ax.tick_params(axis=name, which=which, **params)
            getattr(ax, f"set_{name}lim")(style[f"{name}lim"])  # after the ticks, which can widen the limits
            getattr(ax, f"set_{name}label")(style[f"{name}label"], color=style[f"{name}label_color"])
        if style["title"]:
            ax.set_title(style["title"], fontsize=style["title_fontsize"], pad=style.get("title_pad"))
        for name, visible in style["spines"].items():
            ax.spines[name].set_visible(visible)
        if "legend" in style:
            ax.legend(handles=Legends.handles(style["legend"]["entries"]), **style["legend"]["kwargs"])

    @staticmethod
    def draw_axis(ax, panel: str, axis: str):
        """Redraw one recorded axis of MainFigureData.data onto ax."""
        ax_data = MainFigureData.data[panel][axis]
        for line_props in zip(
            ax_data["lines"], ax_data["colors"], ax_data["linestyles"], ax_data["markerstyles"],
            ax_data["labels"], ax_data["linewidths"], ax_data["markersizes"]
        ):
            MainFigureData._draw_line(ax, *line_props)
        MainFigureData.apply_axis_style(ax, ax_data["style"])

    @staticmethod
    def draw_panel(panel: str, axes_by_key: dict):
        """Redraw a panel onto the axes in axes_by_key ({axis key: ax}); recorded twin axes are created with twinx."""
        for axis, ax in axes_by_key.items():
            MainFigureData.draw_axis(ax, panel, axis)
        for axis, ax_data in MainFigureData.data[panel].items():
            twin_of = ax_data.get("style", {}).get("twin_of") if axis != "figure" else None
            if twin_of in axes_by_key:
                MainFigureData.draw_axis(axes_by_key[twin_of].twinx(), panel, axis)


class Legends:
    """Legend entries as plain data (stored in MainFigureData) and column legends with text-only headers."""

    @staticmethod
    def entry(label, color=None, linestyle='-', marker=None, markersize=None, linewidth=MAIN_LAYOUT.linewidth) -> dict:
        """Legend handle as plain data; legend_handles turns a list of these into Line2D handles."""
        return dict(label=label, color=color, linestyle=linestyle, marker=marker, markersize=markersize, linewidth=linewidth)

    @staticmethod
    def handles(entries: list[dict]) -> list:
        from matplotlib.lines import Line2D
        return [Line2D([], [], **entry) for entry in entries]

    @staticmethod
    def headed_columns(columns: list) -> list[dict]:
        """Legend entries for columns [(header, entries), ...]: each column starts with a text-only header.
        The legend fills column-wise, so shorter columns are padded with blank entries."""
        n_rows = max(len(entries) for _, entries in columns)
        flat_entries = []
        for header, entries in columns:
            flat_entries += [Legends.entry(header, linestyle='none')] + list(entries)
            flat_entries += [Legends.entry(' ', linestyle='none')] * (n_rows - len(entries))
        return flat_entries

    @staticmethod
    def collapse_headers(legend):
        """Headers have no handle: collapse their empty handle box so they align with the markers."""
        for legend_column in legend._legend_handle_box.get_children():
            header_row = legend_column.get_children()[0]
            header_row.get_children()[0].width = 0
            header_row.sep = 0
