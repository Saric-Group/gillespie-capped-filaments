"""Generate all main-figure PDFs of ``plot_xing_data.ipynb`` without the notebook.

Transcribes the notebook sections, in notebook order:

    Legend                          -> xing_data_legend_only.pdf
    Main Plot B                     -> xing_data_mechanisms_lengths_fnumbers.pdf
    Main Plot D                     -> xing_data_mechanisms.pdf
    Main Plot D V2                  -> xing_data_mechanisms_v2.pdf
    Main Plot C                     -> xing_data_system_fraction.pdf
    Main Plot E                     -> xing_data_single_target_experiment_compare.pdf
    Main Plot E, V2                 -> xing_data_multipliers.pdf
    Main Plot, Full Figure          -> xing_data_main_figure.pdf
    Main Figure V2                  -> xing_data_main_figure_v2.pdf
    Main Plot Reduced               -> xing_data_main_figure_reduced.pdf

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/plot_xing_data_main_figures.py                 # writes to notebooks/main_figures/
    python notebooks/plot_xing_data_main_figures.py --outdir notebooks   # overwrite the notebook's PDFs
    python notebooks/plot_xing_data_main_figures.py --no-prettyfig       # plain matplotlib, no LaTeX

Data: experimental CSVs from ``notebooks/experimental_data`` and the simulation runs in
``experiments/mf_ncappers_caprate_multitarget_*`` (falling back to the NFSSync mirror for the raw .bin files,
exactly like the notebook loader).
"""
import argparse
import json
import os
import sys
from pathlib import Path

NOTEBOOK_DIR = Path(__file__).resolve().parent
EXPERIMENTS_DIR = NOTEBOOK_DIR.parent / "experiments"
NFSSYNC_EXPERIMENTS = Path('/drives/fwodacze/home/NFSSync/capped_filaments/experiments/experiments')

# prettyfig has to be loaded before matplotlib.pyplot is imported
_parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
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
from matplotlib.colors import LogNorm, ListedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator
from scipy.interpolate import CubicSpline
import pandas as pd

from capped_filaments.cgc_interface import CGCAnalysis, MultiFilamentParameters, CGCAnalysisUtilities


# ======================================================================================================
# Figure setup
# ======================================================================================================
fontsize = 9
tickfontsize = fontsize

page_width = 8.26*0.95  # inches, 21 cm, A4
top_height = 2.  # inches, ~5cm
bottom_height = 4.2  # inches, 10.16 cm
exp_markersize = 4
linewidth = 1
plt.rcParams.update({'font.size': fontsize})


class FigColors:
    slmawt_darkblue: str = "#227c7c"
    slmar73_yellow: str = "#d5ac4b"
    ftszl272e_red: str = "#CB465A"


fig_colors = FigColors()

regulator_label = r'$\tilde{N}_{\text{reg}}/\tilde{N}_{\text{FtsZ}}$'


def save(fig, name: str):
    path = ARGS.outdir / name
    fig.savefig(path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"wrote {path}")


# ======================================================================================================
# main_figure_data helpers
# The panel functions (b, c, d, e) plot through plot_and_record, so every line they draw is also stored in
# main_figure_data. The combined figures redraw all panels from this data.
#
# main_figure_data[panel][axis] = {
#     "lines": [{"x", "y", "y_bot", "y_top"}, ...],  # y_bot/y_top only for a fill_between band
#     "colors", "linestyles", "markerstyles", "labels", "linewidths", "markersizes": one entry per line,
#     "style": {...},  # scales, limits, ticks, axis labels, title, legend, spans (see record_axis_style)
# }
# Axes are keyed by roman numerals ("I", "II", ...); a twin axis is keyed "<axis>_twin" and has style["twin_of"].
# main_figure_data[panel]["figure"] holds panel-level labels/legends that belong to no single axis.
# ======================================================================================================
band_alpha = 0.25  # alpha of the fill_between bands
main_figure_data = {}


def _axis_data(panel: str, axis: str) -> dict:
    return main_figure_data.setdefault(panel, {}).setdefault(axis, {
        "lines": [], "colors": [], "linestyles": [], "markerstyles": [], "labels": [],
        "linewidths": [], "markersizes": [], "style": {},
    })


def _draw_line(ax, line, color, linestyle, marker, label, linewidth, markersize):
    if "y_bot" in line:
        ax.fill_between(line["x"], line["y_bot"], line["y_top"], color=color, alpha=band_alpha, linewidth=0)
    ax.plot(
        line["x"], line["y"], color=color, linestyle=linestyle, marker=marker, label=label,
        linewidth=linewidth, markersize=markersize
    )


def plot_and_record(
    ax, panel: str, axis: str, x, y, y_bot=None, y_top=None, color=None, linestyle='-',
    marker=None, label=None, linewidth=linewidth, markersize=None
):
    """Plot a line (with a fill_between band if y_bot/y_top are given) and store it in main_figure_data."""
    line = {"x": np.array(x, dtype=float), "y": np.array(y, dtype=float)}
    if y_bot is not None or y_top is not None:
        line["y_bot"] = np.array(y_bot, dtype=float)
        line["y_top"] = np.array(y_top, dtype=float)
    if color is not None:
        color = mpl.colors.to_hex(color, keep_alpha=True)  # e.g. colormap RGBA tuples -> plain string
    _draw_line(ax, line, color, linestyle, marker, label, linewidth, markersize)

    ax_data = _axis_data(panel, axis)
    ax_data["lines"].append(line)
    ax_data["colors"].append(color)
    ax_data["linestyles"].append(linestyle)
    ax_data["markerstyles"].append(marker)
    ax_data["labels"].append(label)
    ax_data["linewidths"].append(linewidth)
    ax_data["markersizes"].append(markersize)


def legend_entry(label, color=None, linestyle='-', marker=None, markersize=None, linewidth=linewidth) -> dict:
    """Legend handle as plain data; legend_handles turns a list of these into Line2D handles."""
    return dict(label=label, color=color, linestyle=linestyle, marker=marker, markersize=markersize, linewidth=linewidth)


def legend_handles(entries: list[dict]) -> list:
    return [Line2D([], [], **entry) for entry in entries]


def record_axis_style(panel: str, axis: str, ax, twin_of: str = None, **extra):
    """Store the final look of ax (call it once the axis is finished). extra overrides/extends the
    recorded keys, e.g. legend={"entries": [...], "kwargs": {...}}, spans=[{"xmin", "xmax", "color"}],
    title_pad=2."""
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
    _axis_data(panel, axis)["style"] = style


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
        ax.legend(handles=legend_handles(style["legend"]["entries"]), **style["legend"]["kwargs"])


def draw_axis(ax, panel: str, axis: str):
    """Redraw one recorded axis of main_figure_data onto ax."""
    ax_data = main_figure_data[panel][axis]
    for line_props in zip(
        ax_data["lines"], ax_data["colors"], ax_data["linestyles"], ax_data["markerstyles"],
        ax_data["labels"], ax_data["linewidths"], ax_data["markersizes"]
    ):
        _draw_line(ax, *line_props)
    apply_axis_style(ax, ax_data["style"])


def draw_panel(panel: str, axes_by_key: dict):
    """Redraw a panel onto the axes in axes_by_key ({axis key: ax}); recorded twin axes are created with twinx."""
    for axis, ax in axes_by_key.items():
        draw_axis(ax, panel, axis)
    for axis, ax_data in main_figure_data[panel].items():
        twin_of = ax_data.get("style", {}).get("twin_of") if axis != "figure" else None
        if twin_of in axes_by_key:
            draw_axis(axes_by_key[twin_of].twinx(), panel, axis)


def headed_legend_columns(columns: list) -> list[dict]:
    """Legend entries for columns [(header, entries), ...]: each column starts with a text-only header.
    The legend fills column-wise, so shorter columns are padded with blank entries."""
    n_rows = max(len(entries) for _, entries in columns)
    flat_entries = []
    for header, entries in columns:
        flat_entries += [legend_entry(header, linestyle='none')] + list(entries)
        flat_entries += [legend_entry(' ', linestyle='none')] * (n_rows - len(entries))
    return flat_entries


def collapse_legend_headers(legend):
    """Headers have no handle: collapse their empty handle box so they align with the markers."""
    for legend_column in legend._legend_handle_box.get_children():
        header_row = legend_column.get_children()[0]
        header_row.get_children()[0].width = 0
        header_row.sep = 0


def log_fraction_ticks(zero_xpos):
    """Ticks at powers of two from zero_xpos to 1, labelled "0", "1/2^n", ..., "1"."""
    xticks = 2**np.arange(np.round(np.log2(zero_xpos), 0), 1)
    xticklabels = [f"1/{int(1/x)}" for x in xticks]
    xticklabels = ["0"] + xticklabels[1:-1] + ["1"]
    return xticks, xticklabels


# ======================================================================================================
# Experimental data
# ======================================================================================================
class FluorescenceData:
    def __init__(self, data_path: Path):
        self.data_path = data_path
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
    def __init__(self, data_path: Path):
        self.data_path = data_path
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


ftsz_concentration = 1.25  # muM, concentration of FtsZ in the experiments, used to normalize the x-axis


def load_experimental_datasets() -> list[ExperimentData]:
    experimental_directory = NOTEBOOK_DIR / 'experimental_data'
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


# ======================================================================================================
# Simulation data
# ======================================================================================================
target_directories = [
    "mf_ncappers_caprate_multitarget_cap",
    "mf_ncappers_caprate_multitarget_capseq_highseq_new",
    'mf_ncappers_caprate_multitarget_highseq_new',
    'mf_ncappers_caprate_multitarget_split',
]
run_labels = ["capping", "capping + sequestering", "sequestering", "splitting"]
# matched by position with run_labels
selectors = (
    ("capping_multiplier", 1),
    ("capping_multiplier", 1),
    ("capping_multiplier", 1),
    ("capping_multiplier", 1),
)
settings = (
    {"linestyle": "solid", "color": "#debb2a", "label": 'cap.'},
    {"linestyle": (5, (10, 3)), "color": "#765a1d", "label": 'cap.+seq.'},
    {"linestyle": ':', "color": "#100F0D", "label": 'seq.'},
    {"linestyle": 'dashed', "color": "#359398", "label": 'sev.'},
)
l_lowest = 3  # minimum filament length counted in Main Plot B


def _load_evaluations(subdir: Path) -> dict:
    try:
        results_dict = CGCAnalysisUtilities.load_evaluations(subdir, verbose=False)
    except Exception:
        results_dict = {}
    if len(results_dict) == 0:
        # raw .bin files are not kept locally, fall back to the NFSSync mirror
        experiment = str(subdir).split('experiments', 1)[-1].lstrip('/\\')
        try:
            results_dict = CGCAnalysisUtilities.load_evaluations(NFSSYNC_EXPERIMENTS / experiment, verbose=False)
        except Exception:
            print(f"Error loading evaluations for {subdir} (also not found in NFSSync).")
            results_dict = {}
    return results_dict


def load_results_from_dir(dir_path: Path, results_list: list, label: str = None):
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

        results_dict = _load_evaluations(subdir)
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


def add_min_length_columns(results_df: pd.DataFrame):
    """Mean length / polymer count of filaments with L >= l_lowest from the length histograms."""
    for row_index, row in results_df.iterrows():
        if not row['finished']:
            continue
        length_hist = row['length_hist']
        hist_values = (length_hist.to_numpy() if isinstance(length_hist, pd.DataFrame) else np.asarray(length_hist)).ravel()

        if isinstance(row.get('length_bin_edges'), pd.DataFrame):
            bin_edges = row['length_bin_edges'].to_numpy().ravel()
        elif 'length_bin_edges' in row:
            bin_edges = np.asarray(row['length_bin_edges']).ravel()
        else:
            bin_edges = np.arange(len(hist_values) + 1)

        if len(bin_edges) == len(hist_values) + 1:
            x_values = 0.5 * (bin_edges[:-1] + bin_edges[1:])
        else:
            x_values = np.arange(len(hist_values))

        where_integrate = x_values >= l_lowest
        if not np.any(where_integrate):
            histogram_integrator, min_length_weight = 0, 0
        else:
            histogram_integrator = np.trapezoid(hist_values[where_integrate]*x_values[where_integrate], x_values[where_integrate])
            min_length_weight = np.trapezoid(hist_values[where_integrate], x_values[where_integrate])/np.trapezoid(hist_values, x_values)
        results_df.at[row_index, f'mean_length{l_lowest}'] = histogram_integrator
        results_df.at[row_index, f'mean_polymer_count{l_lowest}'] = row['mean_polymer_count'] * min_length_weight


# ------------------------------------------------------------------------------------------------------
# Spread over time within a run (error bands of the simulated curves)
# The bands are the steady-state fluctuations (temporal standard deviations), not the uncertainty of the means
# (< 2 % everywhere). They are computed per run by `cgc_interface calculate-temporal-spreads` (Snakemake rule
# temporal_spreads, CGCAnalysis.calculate_temporal_spreads) and read from evaluations/temporal_spreads.json by
# CGCAnalysisUtilities.load_evaluations:
#   std_t_fluorescence       recovered FRAP fluorescence after the last bleach (fluorescence curves)
#   std_t_inv_addition_rate  1/k_on^eff from blocks of simulation time (recovery estimate)
#   std_t_count3, std_t_len3 filaments with L >= 3 (panel b)
#   std_t_cappers / std_t_sequestrated / std_t_capped  bound regulators (panel c)
# ------------------------------------------------------------------------------------------------------
SPREAD_COLUMNS = (
    "std_t_fluorescence", "mean_t_fluorescence", "t_window_fluorescence",
    f"std_t_count{l_lowest}", f"std_t_len{l_lowest}", "std_t_inv_addition_rate",
    "std_t_cappers", "std_t_sequestrated", "std_t_capped",
)


def raw_run_dir(run_dir: Path) -> Path:
    """Directory that holds the raw .bin files: the run itself, or its NFSSync mirror."""
    if (run_dir / "gillespie_lengths.bin").exists():
        return run_dir
    return NFSSYNC_EXPERIMENTS / str(run_dir).split('experiments', 1)[-1].lstrip('/\\')


def add_temporal_spreads(results_df: pd.DataFrame):
    """Fill in spreads for finished runs without evaluations/temporal_spreads.json (computed, not saved), then
    check the plotted mean_fluorescence against the mean of the recovered FRAP window."""
    for column in SPREAD_COLUMNS:
        if column not in results_df:
            results_df[column] = np.nan
    missing = results_df['finished'] & results_df['std_t_fluorescence'].isna()
    if missing.any():
        print(f"Warning: {int(missing.sum())} runs have no evaluations/temporal_spreads.json, computing them now "
              "(run `cgc_interface calculate-temporal-spreads -d <run>` to store them).")
        for row_index in results_df.index[missing]:
            spreads = CGCAnalysis.calculate_temporal_spreads(
                raw_run_dir(Path(results_df.at[row_index, 'dirpath'])), min_length=l_lowest
            )
            for column in SPREAD_COLUMNS:
                results_df.at[row_index, column] = spreads.get(column, np.nan)

    finished = results_df[results_df['finished']]
    deviation = (finished['mean_fluorescence'] / finished['mean_t_fluorescence'] - 1).abs()
    if (deviation > 0.02).any():
        print(f"Note: mean_fluorescence differs by > 2 % from the mean of the recovered FRAP window in "
              f"{int((deviation > 0.02).sum())}/{len(finished)} runs (max {100*deviation.max():.1f} %).")


def load_simulations() -> pd.DataFrame:
    results_list: list[dict] = []
    for dir_name, label in zip(target_directories, run_labels):
        dir_path = EXPERIMENTS_DIR / dir_name
        if not dir_path.exists():
            print(f"Warning: Directory {dir_path} does not exist. Skipping.")
            continue
        load_results_from_dir(dir_path, results_list, label=label)
        print(f"Loaded {dir_name}")

    results_df = pd.DataFrame(results_list)
    results_df['finished'] = results_df['finished'].fillna(False).astype(bool)
    results_df.sort_values(['capper_reservoir'], inplace=True)
    add_min_length_columns(results_df)
    add_temporal_spreads(results_df)
    return results_df


def band(values, spreads, reference):
    """(values - spreads, values + spreads) / reference: the error band of a normalised curve."""
    values, spreads = np.asarray(values, dtype=float), np.asarray(spreads, dtype=float)
    return (values - spreads) / reference, (values + spreads) / reference


def select_mechanism(results_df, label, selector_kv_pair):
    target_df = results_df[results_df["label"] == label]
    return target_df[(target_df[selector_kv_pair[0]] == selector_kv_pair[1]) & target_df['finished']]


# ======================================================================================================
# Legend
# ======================================================================================================
def figure_legend(experimental_datasets):
    handles = [
        Line2D([0], [0], linestyle=setting['linestyle'], color=setting['color'], label=setting['label'],
               linewidth=linewidth)
        for setting in settings
    ] + [
        Line2D([0], [0], linestyle='-', marker='o', color=data.plot_params.get('color', None),
               label=data.label, markersize=exp_markersize)
        for data in experimental_datasets
    ]
    handles[::2], handles[1::2] = handles[:4], handles[4:]

    fig, ax = plt.subplots(figsize=(page_width, 1.5))
    ax.legend(handles=handles, ncol=4, loc='center', frameon=False)
    ax.axis('off')
    save(fig, 'xing_data_legend_only.pdf')


# ======================================================================================================
# Main Plot B: lengths and counts based on histograms
# ======================================================================================================
def figure_b(results_df):
    fig, axes = plt.subplots(1, 2, figsize=(page_width/2.05, top_height), sharex=True)
    main_figure_data["b"] = {}

    selected_df = pd.concat([
        select_mechanism(results_df, label, selector_kv_pair)
        for label, selector_kv_pair in zip(run_labels, selectors)
    ])
    zero_xpos = selected_df[selected_df['capper_reservoir'] > 0]['capper_reservoir'].min() / selected_df['monomer_reservoir'].max()
    zero_xpos /= 2.

    legend_entries = []
    for ii, (label, selector_kv_pair) in enumerate(zip(run_labels, selectors)):
        cur_settings = settings[ii]
        target_df = select_mechanism(results_df, label, selector_kv_pair)
        if not len(target_df):
            print(f"Warning: No data found for label {label} with selector {selector_kv_pair}.")
            continue

        capper_fractions = (target_df["capper_reservoir"] / target_df["monomer_reservoir"]).to_numpy(dtype=float)
        plot_fractions = np.array(capper_fractions)
        plot_fractions[0] = zero_xpos

        mean_length_min_length = target_df[f'mean_length{l_lowest}'].to_numpy(dtype=float)
        mean_polymer_count_min_length = target_df[f'mean_polymer_count{l_lowest}'].to_numpy(dtype=float)
        length_bot, length_top = band(
            mean_length_min_length, target_df[f'std_t_len{l_lowest}'], mean_length_min_length[0]
        )
        count_bot, count_top = band(
            mean_polymer_count_min_length, target_df[f'std_t_count{l_lowest}'], mean_polymer_count_min_length[0]
        )

        plot_and_record(
            axes[0], "b", "I", plot_fractions, mean_length_min_length/mean_length_min_length[0],
            y_bot=length_bot, y_top=length_top,
            color=cur_settings['color'], linestyle=cur_settings['linestyle'], label=cur_settings['label'],
            linewidth=linewidth
        )
        legend_entries.append(legend_entry(cur_settings['label'], cur_settings['color'], cur_settings['linestyle']))
        plot_and_record(
            axes[1], "b", "II", plot_fractions, mean_polymer_count_min_length/mean_polymer_count_min_length[0],
            y_bot=count_bot, y_top=count_top,
            color=cur_settings['color'], linestyle=cur_settings['linestyle'], label=cur_settings['label'],
            linewidth=linewidth
        )

    xticks, xticklabels = log_fraction_ticks(zero_xpos)
    for ax in axes:
        ax.set_xscale('log')
        ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False, labelsize=fontsize)
        ax.set_xticks(xticks[::2], labels=xticklabels[::2], fontsize=tickfontsize)
        # full frame like panels c, d and e (the notebook cell hides the top and right spines)
        ax.tick_params(axis='y', which='both', left=True, right=False, labelleft=True, labelsize=tickfontsize)
        ax.set_xlabel(regulator_label, fontsize=fontsize)

    axes[0].set_ylabel(r'Filament length $\langle \text{L} \rangle / \text{L}_0$', fontsize=fontsize)
    axes[1].set_ylabel(r'Filament number $\langle \text{N}_{\text{fil}} \rangle / \text{N}_{0}$', fontsize=fontsize)
    axes[1].set_yscale('log')

    b_legend = {
        "entries": legend_entries,
        "kwargs": dict(fontsize=fontsize, frameon=False, loc='upper right', labelspacing=0.2, handlelength=1),
    }
    axes[0].legend(handles=legend_handles(b_legend["entries"]), **b_legend["kwargs"])

    record_axis_style("b", "I", axes[0], legend=b_legend)
    record_axis_style("b", "II", axes[1])
    save(fig, 'xing_data_mechanisms_lengths_fnumbers.pdf')


# ======================================================================================================
# Main Plot D: comparing mechanisms to experiments (original 2 x 1 version)
# ======================================================================================================
def figure_d(results_df, experimental_datasets):
    fig, axes = plt.subplots(2, 1, figsize=(page_width/3.05, 4), sharex=False)

    target_experiment_data = experimental_datasets[2]  # as in the notebook (currently SlmA wt + DNA)
    exp_color = target_experiment_data.plot_params.get('color', None)

    plot_rel_recovery_conc = target_experiment_data.recovery_data.concentrations/ftsz_concentration
    plot_rel_fluorescence_conc = target_experiment_data.fluorescence_data.concentrations/ftsz_concentration
    zero_xpos = min(np.min(conc[conc > 0]) for conc in [plot_rel_recovery_conc, plot_rel_fluorescence_conc]) / 2
    plot_rel_recovery_conc[0] = zero_xpos
    plot_rel_fluorescence_conc[0] = zero_xpos

    for ax, conc, values, mean_values in (
        (axes[1], plot_rel_recovery_conc, target_experiment_data.recovery_data.recovery_times,
         target_experiment_data.recovery_data.mean_recovery_times),
        (axes[0], plot_rel_fluorescence_conc, target_experiment_data.fluorescence_data.intensities,
         target_experiment_data.fluorescence_data.mean_intensity),
    ):
        ax.fill_between(
            conc,
            ExperimentData.normalise(np.min(values, axis=1), mean_values, subtract_min=False),
            ExperimentData.normalise(np.max(values, axis=1), mean_values, subtract_min=False),
            linestyle='None', label=target_experiment_data.label, color=exp_color, alpha=0.25
        )
        ax.plot(
            conc, ExperimentData.normalise(mean_values, mean_values, subtract_min=False),
            marker='o', markersize=exp_markersize, label=target_experiment_data.label, color=exp_color,
            alpha=1., linewidth=linewidth
        )

    for ax in axes:
        ax.set_xscale('log')
    axes[1].set_ylim((-0.2, 1.2))
    axes[0].set_ylim((-0.25, 1.3))

    recovery_experiment_upper = np.log2(np.max(target_experiment_data.recovery_data.concentrations/ftsz_concentration))
    for ii, (label, selector_kv_pair) in enumerate(zip(run_labels, selectors)):
        cur_settings = settings[ii]
        target_df = select_mechanism(results_df, label, selector_kv_pair)
        if not len(target_df):
            print(f"Warning: No data found for label {label} with selector {selector_kv_pair}.")
            continue

        mean_fluorescence = np.asarray([data['mean_fluorescence'] for _, data in target_df.iterrows()], dtype=np.float32)
        on_rates = np.asarray([data['effective_rates'][3] for _, data in target_df.iterrows()], dtype=np.float32)
        capper_fractions = (target_df['capper_reservoir'] / target_df['monomer_reservoir'].unique()[0]).to_numpy(dtype=float)
        plot_fractions = np.array(capper_fractions)
        plot_fractions[0] = zero_xpos

        is_in_recovery_experiment = np.log2(plot_fractions) <= recovery_experiment_upper
        recovery_estimate = 1./on_rates
        recovery_estimate[recovery_estimate < 0] = 0
        recovery_norm = np.max(recovery_estimate[is_in_recovery_experiment])
        relative_recovery_estimate = recovery_estimate/recovery_norm
        normalized_fluorescence = mean_fluorescence / mean_fluorescence[0]

        axes[1].fill_between(plot_fractions, *band(recovery_estimate, target_df['std_t_inv_addition_rate'], recovery_norm),
                             color=cur_settings['color'], alpha=band_alpha, linewidth=0)
        axes[0].fill_between(plot_fractions, *band(mean_fluorescence, target_df['std_t_fluorescence'], mean_fluorescence[0]),
                             color=cur_settings['color'], alpha=band_alpha, linewidth=0)
        axes[1].plot(plot_fractions, relative_recovery_estimate, color=cur_settings['color'],
                     linestyle=cur_settings['linestyle'], linewidth=linewidth)
        axes[0].plot(plot_fractions, normalized_fluorescence, color=cur_settings['color'],
                     linestyle=cur_settings['linestyle'], linewidth=linewidth)

    axes[1].set_ylabel('rel. \nrecovery time (a.u.)', fontsize=fontsize)
    axes[0].set_ylabel('rel. flourescence (a.u.)', fontsize=fontsize)
    axes[1].set_xlabel(regulator_label, fontsize=fontsize)

    for ax in axes:
        ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False, labelsize=fontsize)
    xticks, xticklabels = log_fraction_ticks(zero_xpos)
    axes[0].set_xticks(xticks[::2], labels=xticklabels[::2])
    axes[1].set_xticks(xticks, labels=xticklabels)

    for ax in axes:
        ylim = ax.get_ylim()
        ax.fill_between([zero_xpos, 2**recovery_experiment_upper], ylim[0], ylim[1], color='#00000016')
        ax.set_ylim(ylim)
    axes[0].set_xlim((zero_xpos, axes[0].get_xlim()[1]))
    axes[1].set_xlim((zero_xpos, 2**recovery_experiment_upper))
    save(fig, 'xing_data_mechanisms.pdf')


# ======================================================================================================
# Main Plot D V2: experiment on top, one panel per mechanism (2 x 2) below, twin recovery axes
# ======================================================================================================
def figure_d_v2(results_df, experimental_datasets):
    fluorescence_color = "#100F0D"
    recovery_color = "#509197"
    show_recovery_range = False  # faint grey band marking the experimental recovery range

    v2_experiment = next(data for data in experimental_datasets if "L272E" in data.label)
    fluorescence_data = v2_experiment.fluorescence_data
    recovery_data = v2_experiment.recovery_data

    exp_fluorescence_conc = fluorescence_data.concentrations / ftsz_concentration
    exp_recovery_conc = recovery_data.concentrations / ftsz_concentration
    zero_xpos = min(np.min(conc[conc > 0]) for conc in [exp_recovery_conc, exp_fluorescence_conc]) / 2
    exp_fluorescence_conc[exp_fluorescence_conc == 0] = zero_xpos
    exp_recovery_conc[exp_recovery_conc == 0] = zero_xpos
    recovery_xmax = np.max(exp_recovery_conc)

    d_height_ratios = [1, 1.5]
    fig = plt.figure(figsize=(page_width/3.05, bottom_height), layout='constrained')
    subfig_top, subfig_bottom = fig.subfigures(2, 1, height_ratios=d_height_ratios)
    ax_top = subfig_top.subplots()
    axes_bottom = subfig_bottom.subplots(2, 2, sharex=True, sharey=True)

    fluorescence_axes = [ax_top] + list(axes_bottom.flat)
    recovery_axes = [ax.twinx() for ax in fluorescence_axes]
    d_axis_keys = ["I", "II", "III", "IV", "V"]  # top, then the 2 x 2 grid row by row; twins are "<key>_twin"
    main_figure_data["d"] = {}

    def _exp_band(values, mean_values):
        return (
            ExperimentData.normalise(np.min(values, axis=1), mean_values, subtract_min=False),
            ExperimentData.normalise(np.max(values, axis=1), mean_values, subtract_min=False),
        )

    band_bot, band_top = _exp_band(fluorescence_data.intensities, fluorescence_data.mean_intensity)
    plot_and_record(
        ax_top, "d", "I", exp_fluorescence_conc,
        ExperimentData.normalise(fluorescence_data.mean_intensity, fluorescence_data.mean_intensity, subtract_min=False),
        y_bot=band_bot, y_top=band_top,
        marker='o', markersize=exp_markersize, color=fluorescence_color, linewidth=linewidth
    )
    band_bot, band_top = _exp_band(recovery_data.recovery_times, recovery_data.mean_recovery_times)
    plot_and_record(
        recovery_axes[0], "d", "I_twin", exp_recovery_conc,
        ExperimentData.normalise(recovery_data.mean_recovery_times, recovery_data.mean_recovery_times, subtract_min=False),
        y_bot=band_bot, y_top=band_top,
        marker='o', markersize=exp_markersize, color=recovery_color, linewidth=linewidth
    )
    ax_top.set_title(v2_experiment.label, fontsize=fontsize)

    for ax_key, ax, rec_ax, label, selector_kv_pair, cur_settings in zip(
        d_axis_keys[1:], axes_bottom.flat, recovery_axes[1:], run_labels, selectors, settings
    ):
        target_df = select_mechanism(results_df, label, selector_kv_pair).sort_values('capper_reservoir')
        ax.set_title(cur_settings["label"], fontsize=fontsize, pad=2)
        if not len(target_df):
            print(f"Warning: No data found for label {label} with selector {selector_kv_pair}.")
            continue

        fractions = (target_df['capper_reservoir'] / target_df['monomer_reservoir']).to_numpy(dtype=float)
        plot_fractions = fractions.copy()
        plot_fractions[plot_fractions == 0] = zero_xpos

        mean_fluorescence = target_df['mean_fluorescence'].to_numpy(dtype=float)
        fluorescence_reference = mean_fluorescence[np.argmin(fractions)]
        rel_fluorescence = mean_fluorescence / fluorescence_reference
        fluorescence_bot, fluorescence_top = band(
            mean_fluorescence, target_df['std_t_fluorescence'], fluorescence_reference
        )

        on_rates = np.asarray([row['effective_rates'][3] for _, row in target_df.iterrows()], dtype=float)
        recovery_estimate = 1. / on_rates
        in_recovery_range = plot_fractions <= recovery_xmax
        recovery_norm = np.max(recovery_estimate[in_recovery_range])
        rel_recovery = recovery_estimate / recovery_norm
        recovery_bot, recovery_top = band(recovery_estimate, target_df['std_t_inv_addition_rate'], recovery_norm)

        plot_and_record(
            ax, "d", ax_key, plot_fractions, rel_fluorescence,
            y_bot=fluorescence_bot, y_top=fluorescence_top,
            color=fluorescence_color, linestyle=cur_settings['linestyle'], linewidth=linewidth
        )
        plot_and_record(
            rec_ax, "d", f"{ax_key}_twin", plot_fractions[in_recovery_range], rel_recovery[in_recovery_range],
            y_bot=recovery_bot[in_recovery_range], y_top=recovery_top[in_recovery_range],
            color=recovery_color, linestyle=cur_settings['linestyle'], linewidth=linewidth
        )

    def _common_ylim(axes_list):
        lims = np.array([ax.get_ylim() for ax in axes_list])
        return lims[:, 0].min(), lims[:, 1].max()

    fluorescence_ylim = _common_ylim(fluorescence_axes)
    recovery_ylim = _common_ylim(recovery_axes)
    xmax = max(ax.get_xlim()[1] for ax in fluorescence_axes)
    for ax, rec_ax in zip(fluorescence_axes, recovery_axes):
        ax.set_xscale('log')
        ax.set_xlim((zero_xpos, xmax))
        ax.set_ylim(fluorescence_ylim)
        ax.set_yticks([0, 1], labels=["0", "1"])
        rec_ax.set_ylim(recovery_ylim)
        if show_recovery_range:
            ax.axvspan(zero_xpos, recovery_xmax, color='#00000016', linewidth=0, zorder=0)
        ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False)
        ax.tick_params(axis='y', labelcolor=fluorescence_color, color=fluorescence_color, labelsize=fontsize)
        rec_ax.tick_params(axis='y', labelcolor=recovery_color, color=recovery_color, labelsize=fontsize)
        ax.tick_params(axis='x', labelsize=fontsize)

    # twin axes do not share y, so hide inner right-hand labels by hand
    for rec_ax in recovery_axes[1:][0::2]:  # left column of the 2 x 2 grid
        rec_ax.tick_params(axis='y', labelright=False)

    xticks, xticklabels = log_fraction_ticks(zero_xpos)
    xticks[0] = zero_xpos  # put the "0" label exactly on the zero-regulator data point
    ax_top.set_xticks(xticks[::2], labels=xticklabels[::2], fontsize=tickfontsize)
    for bax in axes_bottom[1, :]:
        bax.set_xticks(xticks[::3], labels=xticklabels[::3], fontsize=tickfontsize)
    for ax in fluorescence_axes:  # set_xticks can widen the limits, so reset them
        ax.set_xlim((zero_xpos, xmax))

    ax_top.set_xlabel(regulator_label, fontsize=fontsize)
    subfig_bottom.supxlabel(regulator_label, fontsize=fontsize)

    d_ylabel_left = 'Rel. intensity (a.u.)'
    d_ylabel_right = 'Rel. recovery time (a.u.)'
    fig.supylabel(d_ylabel_left, color=fluorescence_color, fontsize=fontsize)
    fig.text(
        1.0, 0.5, d_ylabel_right, transform=fig.transFigure,
        rotation=90, ha='left', va='center', color=recovery_color, fontsize=fontsize
    )

    d_spans = [dict(xmin=zero_xpos, xmax=recovery_xmax, color='#00000016')] if show_recovery_range else []
    for ax_key, ax, rec_ax in zip(d_axis_keys, fluorescence_axes, recovery_axes):
        record_axis_style("d", ax_key, ax, spans=d_spans, title_pad=None if ax is ax_top else 2)
        record_axis_style("d", f"{ax_key}_twin", rec_ax, twin_of=ax_key)
    main_figure_data["d"]["figure"] = dict(
        height_ratios=d_height_ratios,
        ylabel_left=(d_ylabel_left, fluorescence_color),
        ylabel_right=(d_ylabel_right, recovery_color),
        bottom_xlabel=regulator_label,
    )
    save(fig, 'xing_data_mechanisms_v2.pdf')


# ======================================================================================================
# Main Plot C: single target reservoir depletion
# ======================================================================================================
def figure_c(results_df):
    fig, ax = plt.subplots(1, 1, figsize=(page_width/3.05*2, bottom_height/5.01*2))
    main_figure_data["c"] = {}

    target_label = "capping + sequestering"
    target_index = run_labels.index(target_label)
    target_df = results_df[
        (results_df["label"] == target_label) & (results_df['capping_multiplier'] == 1) & results_df['finished']
    ].copy()

    capping_fraction = (target_df["capper_reservoir"] / target_df["monomer_reservoir"]).to_numpy(dtype=float)
    capper_reservoir = target_df["capper_reservoir"].to_numpy(dtype=float)
    zero_xpos = np.min(capping_fraction[capping_fraction > 0]) / 2
    plot_fractions = capping_fraction.copy()
    plot_fractions[plot_fractions == 0] = zero_xpos

    mean_cappers = target_df["mean_cappers"].to_numpy(dtype=float)
    mean_sequestrated = target_df["mean_sequestrated"].to_numpy(dtype=float)
    mean_actually_capped = mean_cappers - mean_sequestrated
    std_sequestrated = target_df["std_t_sequestrated"].to_numpy(dtype=float)
    std_capped = target_df["std_t_capped"].to_numpy(dtype=float)
    std_free = target_df["std_t_cappers"].to_numpy(dtype=float)  # free = reservoir - all bound regulators

    order = np.argsort(plot_fractions)
    linestyle = settings[target_index]['linestyle']
    seq_fraction = mean_sequestrated[1:] / capper_reservoir[1:]
    plot_and_record(
        ax, "c", "I", plot_fractions[order][1:], seq_fraction,
        y_bot=seq_fraction - std_sequestrated[1:] / capper_reservoir[1:],
        y_top=seq_fraction + std_sequestrated[1:] / capper_reservoir[1:],
        color="#363457", linestyle=linestyle, linewidth=linewidth, label='seq.'
    )
    capped_fraction = mean_actually_capped[order][1:] / capper_reservoir[1:]
    plot_and_record(
        ax, "c", "I", plot_fractions[order][1:], capped_fraction,
        y_bot=capped_fraction - std_capped[order][1:] / capper_reservoir[1:],
        y_top=capped_fraction + std_capped[order][1:] / capper_reservoir[1:],
        color="#725B28", linestyle=linestyle, linewidth=linewidth, label='cap.'
    )
    free_fraction = 1 - ((mean_actually_capped[order][1:] + mean_sequestrated[order][1:]) / capper_reservoir[1:])
    plot_and_record(
        ax, "c", "I", plot_fractions[order][1:], free_fraction,
        y_bot=free_fraction - std_free[order][1:] / capper_reservoir[1:],
        y_top=free_fraction + std_free[order][1:] / capper_reservoir[1:],
        color="#DDBE58", linestyle=linestyle, linewidth=linewidth, label='free'
    )

    ax.set_xlabel(regulator_label)
    ax.set_ylabel(r"fraction of $\tilde{N}_{\text{reg}}$")
    ax.set_xscale('log')
    ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False, labelsize=fontsize)
    xticks, xticklabels = log_fraction_ticks(zero_xpos)
    ax.set_xticks(xticks[::2], labels=xticklabels[::2], fontsize=fontsize)

    ax.set_ylim((0, 1))
    ylims, xlims = ax.get_ylim(), ax.get_xlim()
    ax.set_ylim(ylims)
    ax.set_xlim(xlims)

    c_legend_entries = [
        legend_entry('cap.', "#725B28"),
        legend_entry('seq.', "#363457"),
        legend_entry('free', "#DDBE58"),
    ]
    c_legend = {"entries": c_legend_entries, "kwargs": dict(fontsize=fontsize, frameon=False, ncols=2)}
    ax.legend(handles=legend_handles(c_legend["entries"]), **c_legend["kwargs"])
    record_axis_style("c", "I", ax, legend=c_legend)
    fig.tight_layout()
    save(fig, "xing_data_system_fraction.pdf")


# ======================================================================================================
# Main Plot E: single target multiplier comparison to all experimental data (original 2 x 1 version)
# ======================================================================================================
def figure_e(results_df, experimental_datasets):
    fig, axes = plt.subplots(2, 1, figsize=(page_width/3.05, 4), sharex=False)

    zero_xpos = 1.
    for data in experimental_datasets:
        for conc in (data.recovery_data.concentrations / ftsz_concentration,
                     data.fluorescence_data.concentrations / ftsz_concentration):
            zero_xpos = min(zero_xpos, np.min(conc[conc > 0]) / 2)

    for data in experimental_datasets:
        if "L272E" in data.label:
            continue
        color = data.plot_params.get('color', None)
        for ax, conc, values, mean_values in (
            (axes[1], data.recovery_data.concentrations, data.recovery_data.recovery_times,
             data.recovery_data.mean_recovery_times),
            (axes[0], data.fluorescence_data.concentrations, data.fluorescence_data.intensities,
             data.fluorescence_data.mean_intensity),
        ):
            plot_conc = conc / ftsz_concentration
            plot_conc[0] = zero_xpos
            ax.fill_between(
                plot_conc,
                ExperimentData.normalise(np.min(values, axis=1), mean_values, subtract_min=False),
                ExperimentData.normalise(np.max(values, axis=1), mean_values, subtract_min=False),
                linestyle='None', label=data.label, color=color, alpha=0.25
            )
            ax.plot(
                plot_conc, ExperimentData.normalise(mean_values, mean_values, subtract_min=False),
                marker='o', label=data.label, color=color, alpha=1, linewidth=linewidth, markersize=exp_markersize
            )

    for ax in axes:
        ax.set_xscale('log')
    axes[1].set_ylim((0.4, 1.2))
    axes[0].set_ylim((-0.5, 1.3))

    # colours of the capping multipliers
    target_label = "capping + sequestering"
    target_index = run_labels.index(target_label)
    target_df = results_df[(results_df["label"] == target_label)].copy()
    sorted_multipliers = np.sort(target_df["capping_multiplier"].unique())

    base_rgb = np.array(to_rgb(settings[target_index]["color"]))
    target_light = np.array(to_rgb("#4EA496"))
    target_dark = np.array(to_rgb("#132824"))
    shade_colors = []
    central_index = (len(sorted_multipliers) - 1) / 2.
    for ii in range(len(sorted_multipliers)):
        if ii < central_index:
            t = ii / central_index
            shade_colors.append(target_light * (1.0 - t) + base_rgb * t)
        elif ii > central_index:
            t = (ii - central_index) / (len(sorted_multipliers) - central_index - 1)
            shade_colors.append(base_rgb * (1.0 - t) + target_dark * t)
        else:
            shade_colors.append(base_rgb)
    cmap = ListedColormap(shade_colors, name=f"{target_label.replace(' ', '_')}_shades")
    norm = LogNorm(vmin=sorted_multipliers.min()*2**(-0.5), vmax=sorted_multipliers.max()*2**(0.5))

    # the notebook uses the last experimental dataset (SlmA wt) for the experimental ranges
    range_experiment = experimental_datasets[-1]
    recovery_experiment_upper = np.log2(np.max(range_experiment.recovery_data.concentrations/ftsz_concentration))

    handles = []
    for iim, multiplier in enumerate(sorted_multipliers):
        if iim % 2:
            continue
        plot_df = results_df[
            (results_df["label"] == target_label) & (results_df['capping_multiplier'] == multiplier)
            & results_df['finished']
        ].copy()

        mean_fluorescence = np.asarray([data['mean_fluorescence'] for _, data in plot_df.iterrows()], dtype=np.float32)
        on_rates = np.asarray([data['effective_rates'][3] for _, data in plot_df.iterrows()], dtype=np.float32)
        capper_fractions = (plot_df['capper_reservoir'] / plot_df['monomer_reservoir'].unique()[0]).to_numpy(dtype=float)
        plot_fractions = np.array(capper_fractions)
        plot_fractions[0] = zero_xpos

        is_in_recovery_experiment = np.log2(plot_fractions) <= recovery_experiment_upper
        recovery_estimate = 1./on_rates
        recovery_estimate[recovery_estimate < 0] = 0
        recovery_norm = np.max(recovery_estimate[is_in_recovery_experiment])
        relative_recovery_estimate = recovery_estimate/recovery_norm
        normalized_fluorescence = mean_fluorescence / mean_fluorescence[0]

        color = cmap(norm(multiplier))
        axes[1].fill_between(plot_fractions, *band(recovery_estimate, plot_df['std_t_inv_addition_rate'], recovery_norm),
                             color=color, alpha=band_alpha, linewidth=0)
        axes[0].fill_between(plot_fractions, *band(mean_fluorescence, plot_df['std_t_fluorescence'], mean_fluorescence[0]),
                             color=color, alpha=band_alpha, linewidth=0)
        axes[1].plot(plot_fractions, relative_recovery_estimate, color=color,
                     linestyle=settings[target_index]['linestyle'], linewidth=linewidth)
        axes[0].plot(plot_fractions, normalized_fluorescence, color=color,
                     linestyle=settings[target_index]['linestyle'], linewidth=linewidth)
        handles.append(Line2D([0], [0], color=color, linestyle='-', label=f"{multiplier:.2f}", linewidth=linewidth))

    for ax in axes:
        ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False)
    xticks, xticklabels = log_fraction_ticks(zero_xpos)
    axes[0].set_xticks(xticks[::2], labels=xticklabels[::2])
    axes[1].set_xticks(xticks, labels=xticklabels)

    for ax in axes:
        ylim = ax.get_ylim()
        ax.fill_between([zero_xpos, 2**recovery_experiment_upper], ylim[0], ylim[1], color='#00000016')
        ax.set_ylim(ylim)
    axes[0].set_xlim((zero_xpos, axes[0].get_xlim()[1]))
    axes[1].set_xlim((zero_xpos, 2**recovery_experiment_upper))

    axes[1].set_ylabel('rel. \nrecovery time (a.u.)')
    axes[0].set_ylabel('rel. flourescence (a.u.)')
    axes[1].set_xlabel(regulator_label)
    axes[0].legend(
        handles=handles, fontsize=fontsize, loc='lower left',
        frameon=True, framealpha=0.6, title=r'$k_{\text{reg}} [k^0_{\text{reg}}]$', title_fontsize=fontsize
    )
    save(fig, "xing_data_single_target_experiment_compare.pdf")


# ======================================================================================================
# Main Plot E, V2: 2 x 2, experiments / cap.+seq. multiplier scan, intensity / recovery time
# ======================================================================================================
e_v2_target_label = "capping + sequestering"  # results_df label of the multiplier scan
e_v2_base_color = "#2C5D55"   # multiplier 1
e_v2_light_color = "#4EA496"  # smallest multiplier
e_v2_dark_color = "#132824"   # largest multiplier
e_v2_every_nth_multiplier = 2  # every other multiplier (0.25, 1, 4)


def multiplier_colormap(sorted_multipliers: np.ndarray):
    """Shades from light (small k_reg) through the base colour (middle) to dark (large k_reg)."""
    base_rgb = np.array(to_rgb(e_v2_base_color))
    target_light = np.array(to_rgb(e_v2_light_color))
    target_dark = np.array(to_rgb(e_v2_dark_color))

    shade_colors = []
    central_index = (len(sorted_multipliers) - 1) / 2.
    for ii in range(len(sorted_multipliers)):
        if ii < central_index:
            t = ii / central_index
            shade_colors.append(target_light * (1.0 - t) + base_rgb * t)
        elif ii > central_index:
            t = (ii - central_index) / (len(sorted_multipliers) - central_index - 1)
            shade_colors.append(base_rgb * (1.0 - t) + target_dark * t)
        else:
            shade_colors.append(base_rgb)

    cmap = ListedColormap(shade_colors, name="capping_sequestering_shades")
    norm = LogNorm(vmin=sorted_multipliers.min()*2**(-0.5), vmax=sorted_multipliers.max()*2**(0.5))
    return cmap, norm


def figure_e_v2(results_df, experimental_datasets):
    e_v2_settings = settings[run_labels.index(e_v2_target_label)]
    scan_df = results_df[results_df['label'] == e_v2_target_label].sort_values(['capping_multiplier', 'capper_reservoir'])

    zero_xpos = min(
        np.min(conc[conc > 0]) / 2
        for data in experimental_datasets
        for conc in (data.recovery_data.concentrations / ftsz_concentration,
                     data.fluorescence_data.concentrations / ftsz_concentration)
    )
    recovery_xmax = max(np.max(data.recovery_data.concentrations) for data in experimental_datasets) / ftsz_concentration

    fig, ax_array = plt.subplots(2, 2, figsize=(page_width/3.025*2, bottom_height/5.01*3), layout='constrained')
    axes = (ax_array[0, 0], ax_array[1, 0], ax_array[0, 1], ax_array[1, 1])
    ax_exp_int, ax_sim_int, ax_exp_rec, ax_sim_rec = axes
    ax_sim_int.sharex(ax_exp_int)
    ax_sim_rec.sharex(ax_exp_rec)
    intensity_axes = (ax_exp_int, ax_sim_int)
    e_axis_keys = ("I", "II", "III", "IV")  # same order as axes
    main_figure_data["e"] = {}

    def _exp_band(values, mean_values):
        return (
            ExperimentData.normalise(np.min(values, axis=1), mean_values, subtract_min=False),
            ExperimentData.normalise(np.max(values, axis=1), mean_values, subtract_min=False),
        )

    exp_entries = []
    for data in experimental_datasets:
        color = data.plot_params.get('color', None)
        for ax, ax_key, conc, values, mean_values in (
            (ax_exp_int, "I", data.fluorescence_data.concentrations, data.fluorescence_data.intensities,
             data.fluorescence_data.mean_intensity),
            (ax_exp_rec, "III", data.recovery_data.concentrations, data.recovery_data.recovery_times,
             data.recovery_data.mean_recovery_times),
        ):
            plot_conc = conc / ftsz_concentration
            plot_conc[plot_conc == 0] = zero_xpos
            band_bot, band_top = _exp_band(values, mean_values)
            plot_and_record(
                ax, "e", ax_key, plot_conc, ExperimentData.normalise(mean_values, mean_values, subtract_min=False),
                y_bot=band_bot, y_top=band_top,
                marker='o', markersize=exp_markersize, color=color, linewidth=linewidth, label=data.label
            )
        exp_entries.append(legend_entry(data.label, color, marker='o', markersize=exp_markersize, linewidth=linewidth))

    sorted_multipliers = np.sort(scan_df['capping_multiplier'].dropna().unique())
    cmap, norm = multiplier_colormap(sorted_multipliers)

    sim_entries = []
    for multiplier in sorted_multipliers[::e_v2_every_nth_multiplier]:
        plot_df = scan_df[(scan_df['capping_multiplier'] == multiplier) & scan_df['finished']].sort_values('capper_reservoir')
        if not len(plot_df):
            print(f"Warning: No finished runs for capping multiplier {multiplier}.")
            continue
        color = cmap(norm(multiplier))

        fractions = (plot_df['capper_reservoir'] / plot_df['monomer_reservoir']).to_numpy(dtype=float)
        plot_fractions = fractions.copy()
        plot_fractions[plot_fractions == 0] = zero_xpos

        mean_fluorescence = plot_df['mean_fluorescence'].to_numpy(dtype=float)
        fluorescence_reference = mean_fluorescence[np.argmin(fractions)]
        rel_fluorescence = mean_fluorescence / fluorescence_reference
        fluorescence_bot, fluorescence_top = band(mean_fluorescence, plot_df['std_t_fluorescence'], fluorescence_reference)

        on_rates = np.asarray([row['effective_rates'][3] for _, row in plot_df.iterrows()], dtype=float)
        recovery_estimate = 1. / on_rates
        in_recovery_range = plot_fractions <= recovery_xmax
        recovery_norm = np.max(recovery_estimate[in_recovery_range])
        rel_recovery = recovery_estimate / recovery_norm
        recovery_bot, recovery_top = band(recovery_estimate, plot_df['std_t_inv_addition_rate'], recovery_norm)

        plot_and_record(
            ax_sim_int, "e", "II", plot_fractions, rel_fluorescence,
            y_bot=fluorescence_bot, y_top=fluorescence_top,
            color=color, linestyle=e_v2_settings['linestyle'], linewidth=linewidth, label=f"{multiplier:g}"
        )
        plot_and_record(
            ax_sim_rec, "e", "IV", plot_fractions[in_recovery_range], rel_recovery[in_recovery_range],
            y_bot=recovery_bot[in_recovery_range], y_top=recovery_top[in_recovery_range],
            color=color, linestyle=e_v2_settings['linestyle'], linewidth=linewidth, label=f"{multiplier:g}"
        )
        sim_entries.append(legend_entry(f"{multiplier:g}", mpl.colors.to_hex(color), linewidth=linewidth))

    for ax in axes:
        ax.set_xscale('log')
        ax.tick_params(axis='x', which='minor', bottom=False, top=False, labelbottom=False)
        ax.tick_params(labelsize=fontsize)
        ax.axvspan(zero_xpos, recovery_xmax, color='#00000016', linewidth=0, zorder=0)

    xticks, xticklabels = log_fraction_ticks(zero_xpos)
    xticks[0] = zero_xpos

    int_xmax = max(ax.get_xlim()[1] for ax in intensity_axes)
    ax_exp_int.set_xticks(xticks[::3], labels=xticklabels[::3])
    ax_exp_int.set_xlim((zero_xpos, int_xmax))
    for ax in intensity_axes:
        ax.set_yticks([0, 1], labels=["0", "1"])

    in_range = xticks <= recovery_xmax * 1.001
    ax_exp_rec.set_xticks(xticks[in_range][::2], labels=np.array(xticklabels)[in_range][::2])
    ax_exp_rec.set_xlim((zero_xpos, recovery_xmax))

    for ax in (ax_exp_int, ax_exp_rec):
        ax.tick_params(axis='x', which='major', labelbottom=False)
        ax.set_title('Experiments', fontsize=fontsize, pad=2)
    for ax in (ax_sim_int, ax_sim_rec):
        ax.set_title(f'Simulation: {e_v2_settings["label"]}', fontsize=fontsize, pad=2)

    legend_kwargs = dict(
        frameon=False, fontsize=fontsize,
        handlelength=1.5, handletextpad=0.5, labelspacing=0.3, columnspacing=1.5,
    )
    legend_columns = [('Experiments', exp_entries), (r'$k_{\text{cap}}$ $(k_{\text{on}})$', sim_entries)]
    legend = fig.legend(
        handles=legend_handles(headed_legend_columns(legend_columns)),
        loc='outside lower left', ncols=2, **legend_kwargs
    )
    collapse_legend_headers(legend)

    # one y-label per column: blank per-axes labels reserve the space in the layout, then the real labels
    # are centred on their column and the layout is frozen
    column_labels = (
        ((ax_exp_int, ax_sim_int), 'Rel. intensity (a.u.)'),
        ((ax_exp_rec, ax_sim_rec), 'Rel. recovery time (a.u.)'),
    )
    for ax in axes:
        ax.set_ylabel(' ', fontsize=fontsize)
    for ax in (ax_sim_int, ax_sim_rec):
        ax.set_xlabel(' ', fontsize=fontsize)
    fig.canvas.draw()
    to_fig = fig.transFigure.inverted()
    for (ax_upper, ax_lower), label in column_labels:
        label_x = min(to_fig.transform_bbox(ax.yaxis.label.get_window_extent()).x0 for ax in (ax_upper, ax_lower))
        y_center = (ax_upper.get_position().y1 + ax_lower.get_position().y0) / 2
        fig.text(label_x, y_center, label, rotation=90, ha='left', va='center', fontsize=fontsize)
    for ax in (ax_sim_int, ax_sim_rec):
        ax.set_xlabel(regulator_label, fontsize=fontsize)
    fig.set_layout_engine('none')

    # the blank per-axes y-labels only reserve space here; the combined figures use one label per column
    e_spans = [dict(xmin=zero_xpos, xmax=recovery_xmax, color='#00000016')]
    for ax, ax_key in zip(axes, e_axis_keys):
        record_axis_style("e", ax_key, ax, ylabel='', spans=e_spans, title_pad=2)
    main_figure_data["e"]["figure"] = dict(
        column_ylabels=[label for _, label in column_labels],
        legend_columns=legend_columns,
        legend_kwargs=legend_kwargs,
    )
    save(fig, "xing_data_multipliers.pdf")


# ======================================================================================================
# Combined figures, redrawn from main_figure_data
# ======================================================================================================
def draw_main_panel_d(subfig_d):
    """Panel d (top: experiment, bottom: 2 x 2 mechanisms, twin recovery axes) into subfig_d."""
    d_figure = main_figure_data["d"]["figure"]
    subfig_d_top, subfig_d_bottom = subfig_d.subfigures(2, 1, height_ratios=d_figure["height_ratios"])
    d_axes = {"I": subfig_d_top.subplots()}
    d_axes.update(zip(["II", "III", "IV", "V"], subfig_d_bottom.subplots(2, 2).flat))
    draw_panel("d", d_axes)
    subfig_d_bottom.supxlabel(d_figure["bottom_xlabel"], fontsize=fontsize)
    label_text, label_color = d_figure["ylabel_left"]
    subfig_d.supylabel(label_text, color=label_color, fontsize=fontsize)
    label_text, label_color = d_figure["ylabel_right"]
    subfig_d.text(
        1.0, 0.5, label_text, transform=subfig_d.transSubfigure,
        rotation=90, ha='left', va='center', color=label_color, fontsize=fontsize
    )
    return d_axes


def _draw_e_legend(subfig_e):
    e_figure = main_figure_data["e"]["figure"]
    e_legend = subfig_e.legend(
        handles=legend_handles(headed_legend_columns(e_figure["legend_columns"])),
        loc='outside lower left', ncols=2, **e_figure["legend_kwargs"]
    )
    collapse_legend_headers(e_legend)


def draw_main_panel_e(subfig_e):
    """Panel e (2 x 2: experiments / simulation, intensity / recovery) plus its legend into subfig_e."""
    e_figure = main_figure_data["e"]["figure"]
    e_axes = {}
    for column, axis_keys, column_label in zip(
        subfig_e.subfigures(1, 2), (("I", "II"), ("III", "IV")), e_figure["column_ylabels"]
    ):
        e_axes.update(zip(axis_keys, column.subplots(2, 1)))
        column.supylabel(column_label, fontsize=fontsize)
    draw_panel("e", e_axes)
    _draw_e_legend(subfig_e)
    return e_axes


def draw_main_panel_e_labelled(subfig_e, side: str = "left"):
    """Like draw_main_panel_e, but each column y-label is drawn on its own label axes (see below), and the y ticks,
    tick labels and column y-labels can be put on either side ("left" or "right").

    Each column label is the y-label of one empty, frameless axes spanning both rows of the column, so it is centred
    on the column, drawn exactly once, and constrained layout reserves space for it. No invisible placeholder text
    is used: the pgf backend ignores color='none' and would print it. Call pad_e_column_labels(fig) once the whole
    figure is assembled to move the labels clear of the tick labels.
    Returns ({axis key: ax}, [(label axes, (upper ax, lower ax)), ...])."""
    e_figure = main_figure_data["e"]["figure"]
    e_axes, column_label_axes = {}, []
    for column, axis_keys, column_label in zip(
        subfig_e.subfigures(1, 2), (("I", "II"), ("III", "IV")), e_figure["column_ylabels"]
    ):
        grid = column.add_gridspec(2, 1)
        column_axes = (column.add_subplot(grid[0]), column.add_subplot(grid[1]))
        e_axes.update(zip(axis_keys, column_axes))
        label_ax = column.add_subplot(grid[:, 0], frameon=False)
        label_ax.set_xticks([])
        label_ax.set_yticks([])
        label_ax.yaxis.set_label_position(side)
        label_ax.set_ylabel(column_label, fontsize=fontsize)
        label_ax.set_zorder(-1)
        column_label_axes.append((label_ax, column_axes))
    draw_panel("e", e_axes)
    for ax in e_axes.values():
        if side == "right":
            ax.yaxis.tick_right()
        else:
            ax.yaxis.tick_left()
        ax.yaxis.set_label_position(side)
    _draw_e_legend(subfig_e)
    return e_axes, column_label_axes


def pad_e_column_labels(fig, column_label_axes, side: str = "left", gap_points: float = 3.):
    """Set each column label's labelpad to the width of the tick labels it has to clear (measured after a layout
    pass). The label axes and the real axes share their edges, so the pad is the tick-label overhang on `side`."""
    fig.draw_without_rendering()
    for label_ax, column_axes in column_label_axes:
        label_extent = label_ax.get_window_extent()
        overhang = max(
            (label.get_window_extent().x1 - label_extent.x1) if side == "right"
            else (label_extent.x0 - label.get_window_extent().x0)
            for ax in column_axes for label in ax.yaxis.get_ticklabels()
            if label.get_visible() and label.get_text()
        )
        label_ax.yaxis.labelpad = overhang * 72. / fig.dpi + gap_points


def _set_display_position(ax, x0, y0, width, height):
    """Place ax at a bounding box given in display units (positions are relative to the axes' (sub)figure)."""
    bbox = mpl.transforms.Bbox.from_bounds(x0, y0, width, height)
    ax.set_position(mpl.transforms.TransformedBbox(bbox, ax.figure.transSubfigure.inverted()))


def square_e_aligned_to_d(fig, e_axes, column_label_axes, d_top_ax, e_legend, side: str = "left",
                          row_gap_padding_points: float = 6.):
    """Make the 2 x 2 axes of panel e square and align the top of e's upper row with the top of d's top axes.

    Runs after a layout pass and freezes the layout. Each axis keeps its edge on `side` (where its tick labels and
    column label are). The gap between e's rows fits the lower row's titles plus row_gap_padding_points (the upper
    row has no x tick labels). The side length is e's natural axis width unless the lower row would then run into
    the legend (the space below the lower row for its tick and axis labels is kept)."""
    fig.draw_without_rendering()
    fig.set_layout_engine('none')

    extents = {key: ax.get_window_extent() for key, ax in e_axes.items()}
    upper_keys, lower_keys = ("I", "III"), ("II", "IV")
    top = d_top_ax.get_window_extent().y1
    title_height = max(e_axes[key].title.get_window_extent().y1 - extents[key].y1 for key in lower_keys)
    row_gap = title_height + row_gap_padding_points * fig.dpi / 72.
    space_below = min(extents[key].y0 for key in lower_keys) - e_legend.get_window_extent().y1
    lowest_bottom = e_legend.get_window_extent().y1 + space_below

    side_length = min(min(extent.width for extent in extents.values()), (top - row_gap - lowest_bottom) / 2)
    for keys in (upper_keys, lower_keys):
        row_top = top if keys is upper_keys else top - side_length - row_gap
        for key in keys:
            x0 = extents[key].x1 - side_length if side == "right" else extents[key].x0
            _set_display_position(e_axes[key], x0, row_top - side_length, side_length, side_length)

    # re-centre the column labels on the new column height
    for label_ax, (upper_ax, lower_ax) in column_label_axes:
        upper, lower = upper_ax.get_window_extent(), lower_ax.get_window_extent()
        _set_display_position(label_ax, upper.x0, lower.y0, upper.width, upper.y1 - lower.y0)
    return side_length


def layout_e_axes(fig, e_axes, column_label_axes, d_top_ax, d_right_label, gap_points: float = 4.):
    """After the layout is frozen: place the 2 x 2 axes of panel e by hand, all with the same size, as large as the
    space allows with gap_points between neighbouring decorations.

    Vertically: the upper row's top is aligned with the top of d's top axes, the lower row keeps its bottom (clear of
    the legend) and the rows are separated by the lower row's title height plus gap_points.
    Horizontally: e spans from gap_points right of d's right-hand y-label (a plain text constrained layout ignores) to
    gap_points before the figure's right edge. Between the columns there is only the left column's right overhang
    (x tick labels) and the right column's y tick labels and column label, plus gap_points.
    Assumes the y tick labels and column labels are on the left."""
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    gap = gap_points * fig.dpi / 72.
    columns = [(label_ax, column_axes) for label_ax, column_axes in column_label_axes]

    # decorations measured relative to the axes, so they move with them
    deco_left, overhang_right = [], []
    for label_ax, column_axes in columns:
        x0 = column_axes[0].get_window_extent().x0
        x1 = column_axes[0].get_window_extent().x1
        tights = [ax.get_tightbbox(renderer) for ax in column_axes] + [label_ax.yaxis.label.get_window_extent(renderer)]
        deco_left.append(x0 - min(tight.x0 for tight in tights))
        overhang_right.append(max(0., max(ax.get_tightbbox(renderer).x1 for ax in column_axes) - x1))

    left = d_right_label.get_window_extent(renderer).x1 + gap
    right = fig.bbox.x1 - gap
    width = (right - left - sum(deco_left) - sum(overhang_right) - gap) / 2

    upper_keys, lower_keys = ("I", "III"), ("II", "IV")
    extents = {key: ax.get_window_extent() for key, ax in e_axes.items()}
    top = d_top_ax.get_window_extent().y1
    bottom = min(extents[key].y0 for key in lower_keys)
    title_height = max(e_axes[key].title.get_window_extent(renderer).y1 - extents[key].y1 for key in lower_keys)
    height = (top - bottom - title_height - gap) / 2

    x0 = left + deco_left[0]
    for ii, (label_ax, (upper_ax, lower_ax)) in enumerate(columns):
        _set_display_position(upper_ax, x0, top - height, width, height)
        _set_display_position(lower_ax, x0, bottom, width, height)
        _set_display_position(label_ax, x0, bottom, width, top - bottom)  # column label centred on the column
        if ii + 1 < len(columns):
            x0 += width + overhang_right[ii] + gap + deco_left[ii + 1]
    return width, height


def align_axes_tops(axes):
    """Align the top borders of axes (after the layout is frozen) at the lowest of their tops; bottoms stay."""
    extents = [ax.get_window_extent() for ax in axes]
    top = min(extent.y1 for extent in extents)
    for ax, extent in zip(axes, extents):
        _set_display_position(ax, extent.x0, extent.y0, extent.width, top - extent.y0)


def check_panels(*panels):
    missing_panels = [panel for panel in panels if not main_figure_data.get(panel)]
    if missing_panels:
        raise RuntimeError(f"main_figure_data has no data for panel(s) {missing_panels}.")


def figure_main():
    """Top row (top_height), widths 1:1: empty | b. Bottom row (bottom_height), widths 5:4: c over e | d."""
    check_panels("b", "c", "d", "e")
    fig = plt.figure(figsize=(page_width, top_height + bottom_height), layout='constrained')
    subfig_top, subfig_bottom = fig.subfigures(2, 1, height_ratios=[top_height, bottom_height])
    _, subfig_b = subfig_top.subfigures(1, 2, width_ratios=[1, 1])  # left column stays empty
    subfig_left, subfig_d = subfig_bottom.subfigures(1, 2, width_ratios=[5, 4])
    subfig_c, subfig_e = subfig_left.subfigures(2, 1, height_ratios=[2, 3])

    draw_panel("b", dict(zip(["I", "II"], subfig_b.subplots(1, 2))))
    draw_panel("c", {"I": subfig_c.subplots()})
    draw_main_panel_d(subfig_d)
    draw_main_panel_e(subfig_e)
    save(fig, 'xing_data_main_figure.pdf')


def figure_main_v2():
    """Top row (top_height), widths 2:1: b | c. Bottom row (bottom_height), widths 1:2: d | e
    (e on the right, its y ticks, tick labels and column labels on the left)."""
    check_panels("b", "c", "d", "e")
    fig = plt.figure(figsize=(page_width, top_height + bottom_height), layout='constrained')
    subfig_top, subfig_bottom = fig.subfigures(2, 1, height_ratios=[top_height, bottom_height])
    subfig_b, subfig_c = subfig_top.subfigures(1, 2, width_ratios=[2, 1])
    subfig_d, subfig_e = subfig_bottom.subfigures(1, 2, width_ratios=[3, 4])

    b_axes = subfig_b.subplots(1, 2)
    draw_panel("b", dict(zip(["I", "II"], b_axes)))
    c_ax = subfig_c.subplots()
    draw_panel("c", {"I": c_ax})
    d_axes = draw_main_panel_d(subfig_d)
    e_side = "left"  # side of e's y ticks, tick labels and column labels
    e_axes, column_label_axes = draw_main_panel_e_labelled(subfig_e, side=e_side)
    pad_e_column_labels(fig, column_label_axes, side=e_side)
    fig.draw_without_rendering()
    fig.set_layout_engine('none')  # freeze the layout, the axes are moved by hand below
    layout_e_axes(fig, e_axes, column_label_axes, d_axes["I"], subfig_d.texts[-1])
    align_axes_tops([*b_axes, c_ax])
    save(fig, 'xing_data_main_figure_v2.pdf')


def figure_main_reduced(match_axes_size_to: str = "d"):
    """Only panels e | d. The 2 x 2 axes of one panel are resized to the size of the other panel's 2 x 2 axes."""
    check_panels("d", "e")
    fig = plt.figure(figsize=(page_width, bottom_height*5/7), layout='constrained')
    subfig_e, subfig_d = fig.subfigures(1, 2, width_ratios=[1, 1])

    e_axes = draw_main_panel_e(subfig_e)
    d_axes = draw_main_panel_d(subfig_d)

    # lay out once, then freeze the layout so the resized axes stay where they are put
    fig.draw_without_rendering()
    fig.set_layout_engine('none')

    e_grid_axes = [e_axes[axis] for axis in ["I", "II", "III", "IV"]]
    d_grid_axes = [d_axes[axis] for axis in ["II", "III", "IV", "V"]]
    if match_axes_size_to == "d":
        reference_ax, resized_axes = d_axes["II"], e_grid_axes
    else:
        reference_ax, resized_axes = e_axes["II"], d_grid_axes

    reference_extent = reference_ax.get_window_extent()
    for ax in resized_axes:
        extent = ax.get_window_extent()
        new_extent = mpl.transforms.Bbox.from_bounds(
            extent.x0 + (extent.width - reference_extent.width) / 2,
            extent.y0 + (extent.height - reference_extent.height) / 2,
            reference_extent.width, reference_extent.height,
        )
        ax.set_position(mpl.transforms.TransformedBbox(new_extent, ax.figure.transSubfigure.inverted()))
    save(fig, 'xing_data_main_figure_reduced.pdf')


# ======================================================================================================
def main():
    ARGS.outdir.mkdir(parents=True, exist_ok=True)
    os.chdir(NOTEBOOK_DIR)

    experimental_datasets = load_experimental_datasets()
    results_df = load_simulations()

    figure_legend(experimental_datasets)
    figure_b(results_df)
    figure_d(results_df, experimental_datasets)
    figure_d_v2(results_df, experimental_datasets)
    figure_c(results_df)
    figure_e(results_df, experimental_datasets)
    figure_e_v2(results_df, experimental_datasets)
    figure_main()
    figure_main_v2()
    figure_main_reduced()


if __name__ == "__main__":
    main()
