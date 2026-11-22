"""SI figure ``sifig_normalised_fluorescence`` and the fitted fluorescence decreases, from ``analyse_fluorescence.ipynb``.

For every concentration of a dataset in ``experimental_data/<dataset>/fluorescence_vs_time_<conc>.csv``:
  1. fit eq. (gompertz) to the trace before regulator addition (normalisation, notebook cell "pre fit"),
  2. fit it to a window after regulator addition (fitted limit, notebook cell "post fit"),
  3. plot the first replicate with both fits -> ``fluorescence_fit_<conc>.pdf``.
The SI figure is ``fluorescence_fit_01560.pdf`` of ``FtsZ_L272E`` (regulator ratio 1/8).

With ``--export-csv`` the normalised decreases 1 - I_post/I_pre of all replicates are written to
``experimental_data/<dataset>/fluorescence_decrease_<dataset>_fitted.csv`` (as in the notebook). The copies in
``experimental_data/`` that the main figure reads are NOT overwritten; copy by hand once you are happy with the fits.

Usage (inside the ``capped_filaments`` conda env, from anywhere):

    python notebooks/plot_sifig_normalised_fluorescence.py                          # FtsZ_L272E -> notebooks/main_figures/
    python notebooks/plot_sifig_normalised_fluorescence.py --dataset SlmAWTPlusDNA --export-csv
    python notebooks/plot_sifig_normalised_fluorescence.py --no-prettyfig           # plain matplotlib, no LaTeX
"""
import argparse
import json
import sys
from pathlib import Path

NOTEBOOK_DIR = Path(__file__).resolve().parent
EXPERIMENTAL_DATA = NOTEBOOK_DIR / "experimental_data"

# prettyfig has to be loaded before matplotlib.pyplot is imported
_parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
_parser.add_argument("--dataset", default="FtsZ_L272E", help="sub-directory of experimental_data (default: FtsZ_L272E)")
_parser.add_argument("--outdir", type=Path, default=NOTEBOOK_DIR / "main_figures", help="output directory")
_parser.add_argument("--export-csv", action="store_true", help="write fluorescence_decrease_<dataset>_fitted.csv")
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
from matplotlib.lines import Line2D
import pandas as pd
from scipy.optimize import curve_fit

# ======================================================================================================
# Figure setup (as in analyse_fluorescence.ipynb)
# ======================================================================================================
fontsize = 10
page_width = 8.26  # inches, 21 cm, A4
linewidth = 2
plt.rcParams.update({'font.size': fontsize})

ftsz_concentration = 1.25  # muM FtsZ in the experiments

# post fit windows, relative to the regulator addition (event) time
fit_post_wait_time = 120  # s before fit
fit_post_duration = 300  # s duration for fitting
min_post_wait_time = 60  # s wait time before looking for minimum
min_post_duration = 600  # s window for looking for minimum

trace_width = linewidth*2
target_alpha = 0.2
fit_alpha = 0.95


def gompertz_function(x, limit, mult, scale):
    return limit + mult * np.exp(-np.exp(-x / scale))


def replicate_columns(df: pd.DataFrame) -> list[str]:
    return [column for column in df.columns if column != "time_sec"]


def load_traces(data_dir: Path):
    """analyse_fluorescence.ipynb cell 4: one row per concentration with its trace DataFrame."""
    fluorescence_files = sorted(data_dir.glob("fluorescence_vs_time_*.csv"))
    if not fluorescence_files:
        raise FileNotFoundError(f"No fluorescence CSV files found in {data_dir}")

    # translation table for the concentration values based on the file names
    concentrations = ftsz_concentration * 2. ** (-np.arange(len(fluorescence_files)))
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


def fit_pre_addition(data_df: pd.DataFrame, has_background: dict):
    """analyse_fluorescence.ipynb cell 6: event time, background and normalisation (fit before addition)."""
    for row in data_df.itertuples(index=True):
        df = row.trace_df
        time = df["time_sec"]
        event_time = None
        for ii_col, replicate_column in enumerate(replicate_columns(df)):
            trace = df[replicate_column]
            window_end = max(1, len(trace) // 2)
            window_start = (time > 10).index[0]
            trace_windowed = trace.iloc[window_start:window_end]
            begin_max = trace_windowed.max(skipna=True)
            threshold = 0.2 * begin_max if not pd.isna(begin_max) else None

            if threshold is not None:
                below_threshold = trace_windowed.lt(threshold).fillna(False)
                if below_threshold.any():
                    event_time = time.loc[below_threshold[below_threshold].index[0]]
                elif not trace_windowed.dropna().empty:
                    print(f"Warning: No event found for {replicate_column} in {row.file_name}. Using minimum of first fifth as event time.")
                    event_time = time.loc[trace_windowed.dropna().idxmin()]
            data_df.at[row.Index, f"event_time_{ii_col+1}"] = event_time

            fit_mask = time < event_time
            fit_time = time.loc[fit_mask].to_numpy(dtype=float)

            # background: mean of the last 10 points (EDTA added there), if the replicate has one
            if has_background[row.conc_label][ii_col]:
                background_value = trace[trace.last_valid_index()-10:trace.last_valid_index()].mean(skipna=True)
            else:
                background_value = 0
            normalized_trace = trace - background_value

            data_df.at[row.Index, f"background_value_{ii_col+1}"] = float(background_value)
            data_df.at[row.Index, f"fit_pre_lower_{ii_col+1}"] = float(fit_time[0])
            data_df.at[row.Index, f"fit_pre_upper_{ii_col+1}"] = float(fit_time[-1])

            fit_trace = normalized_trace.loc[fit_mask].to_numpy(dtype=float)
            valid_mask = np.isfinite(fit_time) & np.isfinite(fit_trace)
            fit_time, fit_trace = fit_time[valid_mask], fit_trace[valid_mask]

            popt = None
            if fit_time.size >= 4:
                scale_guess = max(1.0, float((fit_time[-1] - fit_time[0]) / 10))
                try:
                    popt, _ = curve_fit(
                        gompertz_function, fit_time - fit_time[0], fit_trace,
                        p0=[float(np.nanmin(fit_trace)), float(np.nanmax(fit_trace)), scale_guess],
                        bounds=([-1e6, -5e6, 1e-6], [1e6, 5.0e6, 1e6]), maxfev=20000,
                    )
                except (RuntimeError, ValueError):
                    print(f"Could not find a fitted curve for {replicate_column} in {row.file_name}. Using fallback limit.")

            if popt is not None:
                expected_limit = float(popt[0] + popt[1])
            else:
                print(f"Warning: Could not fit curve for {replicate_column} in {row.file_name}. Using fallback limit.")
                expected_limit = begin_max
                if expected_limit is None or pd.isna(expected_limit):
                    expected_limit = normalized_trace.max(skipna=True)
                if expected_limit is None or pd.isna(expected_limit):
                    expected_limit = 1.0
                expected_limit = float(expected_limit)

            data_df.at[row.Index, f"normalisation_{ii_col+1}"] = expected_limit
            data_df.at[row.Index, f'pre_limit_{ii_col+1}'] = 1.0  # expected_limit in normalised units
            data_df.at[row.Index, f'pre_max_{ii_col+1}'] = float(np.nanmax(trace.loc[fit_mask])) - float(background_value)
            if f'pre_popt_{ii_col+1}' not in data_df.columns:
                data_df[f'pre_popt_{ii_col+1}'] = None
            data_df.at[row.Index, f'pre_popt_{ii_col+1}'] = popt if popt is not None else []


def fit_post_addition(data_df: pd.DataFrame):
    """analyse_fluorescence.ipynb cell 7: fitted limit after regulator addition."""
    for row in data_df.itertuples(index=True):
        df = row.trace_df
        time = df["time_sec"]
        for ii_col, replicate_column in enumerate(replicate_columns(df)):
            trace = df[replicate_column]
            event_time = getattr(row, f"event_time_{ii_col + 1}", None)
            background_value = getattr(row, f"background_value_{ii_col + 1}", None)
            normalisation = getattr(row, f"normalisation_{ii_col + 1}", None)
            if event_time is None or normalisation is None or normalisation == 0:
                print(f"Warning: Missing event time or normalisation for {replicate_column} in {row.file_name}. Skipping fit.")
                continue

            normalized_trace = (trace - background_value) / normalisation
            centered_time = time - event_time

            selector = (centered_time > fit_post_wait_time) & (centered_time < fit_post_duration + fit_post_wait_time)
            fit_time = time.loc[selector]
            target_trace = normalized_trace.loc[selector].to_numpy(dtype=float)
            target_time = fit_time.to_numpy(dtype=float) - fit_time.iloc[0]

            minimum_selector = (centered_time >= min_post_wait_time) & (centered_time <= min_post_wait_time + min_post_duration)
            data_df.at[row.Index, f"fit_post_wait_{ii_col + 1}"] = float(fit_post_wait_time)
            data_df.at[row.Index, f"fit_post_duration_{ii_col + 1}"] = float(fit_post_duration)
            data_df.at[row.Index, f"fit_post_lower_{ii_col + 1}"] = float(event_time + fit_post_wait_time)
            data_df.at[row.Index, f"fit_post_upper_{ii_col + 1}"] = float(event_time + fit_post_wait_time + fit_post_duration)
            data_df.at[row.Index, f"post_min_{ii_col + 1}"] = float(np.nanmin(normalized_trace.loc[minimum_selector]))

            valid_mask = np.isfinite(target_time) & np.isfinite(target_trace)
            target_time, target_trace = target_time[valid_mask], target_trace[valid_mask]
            if target_time.size < 4:
                print(f"Warning: Not enough points to fit curve for {replicate_column} in {row.file_name}.")
                continue
            try:
                popt, _ = curve_fit(
                    gompertz_function, target_time, target_trace,
                    p0=[float(np.nanmin(target_trace)), 1.0, 50.0],
                    bounds=([-100.0, -500.0, 1e-6], [100.0, 500.0, 1e2]), maxfev=20000,
                )
            except (RuntimeError, ValueError):
                print(f"Warning: Could not fit curve for {replicate_column} in {row.file_name}. Skipping fit.")
                continue

            data_df.at[row.Index, f"post_limit_{ii_col + 1}"] = float(popt[0] + popt[1])
            if f"post_popt_{ii_col + 1}" not in data_df.columns:
                data_df[f"post_popt_{ii_col + 1}"] = None
            data_df.at[row.Index, f"post_popt_{ii_col + 1}"] = popt


def plot_fits(data_df: pd.DataFrame):
    """analyse_fluorescence.ipynb cell 8: first replicate with pre/post fits, one PDF per concentration."""
    handles = [
        Line2D([0], [0], linestyle='-', label='measurement', linewidth=trace_width, alpha=target_alpha, color='tab:blue'),
        Line2D([0], [0], color='grey', linestyle='', marker='s', linewidth=5, label='used for fit', alpha=0.1),
        Line2D([0], [0], color='tab:blue', linestyle='--', label=r'$g(t; A, B, \tau)$'),
        Line2D([0], [0], color='tab:blue', linestyle=':', label=r'$I_{\infty}$'),
        Line2D([0], [0], color='tab:blue', linestyle='', marker='|', label=r'$\Delta I$'),
    ]
    for row in data_df.itertuples(index=True):
        fig, ax = plt.subplots(figsize=(page_width, 4))
        df = row.trace_df
        time = df["time_sec"]

        for ii_col, replicate_column in enumerate(replicate_columns(df)):
            get = lambda name: getattr(row, f"{name}_{ii_col + 1}", None) if f"{name}_{ii_col + 1}" in row._fields else None
            trace = df[replicate_column]
            event_time, background_value, normalisation = get("event_time"), get("background_value"), get("normalisation")
            fit_post_wait = get("fit_post_wait")
            pre_popt, post_popt = get("pre_popt"), get("post_popt")

            normalized_trace = (trace - background_value) / normalisation if normalisation not in (None, 0) else trace
            centered_time = time - event_time

            if pre_popt is None or post_popt is None:
                print(f"Warning: Missing pre or post fit parameters for {replicate_column} in {row.file_name}. Skipping fit.")
                continue

            pre_lower, pre_upper = get("fit_pre_lower"), get("fit_pre_upper")
            post_lower, post_upper = get("fit_post_lower"), get("fit_post_upper")
            pre_interp_time = np.linspace(0, pre_upper - pre_lower)
            post_interp_time = np.linspace(0, post_upper - post_lower)

            line, = ax.plot(centered_time, normalized_trace, label=replicate_column, linewidth=trace_width, alpha=target_alpha)
            ax.plot(pre_interp_time - event_time, gompertz_function(pre_interp_time, *pre_popt) / normalisation,
                    color=line.get_color(), linestyle="--", alpha=fit_alpha, linewidth=linewidth)
            ax.plot(post_interp_time + fit_post_wait, gompertz_function(post_interp_time, *post_popt),
                    color=line.get_color(), linestyle="--", alpha=fit_alpha, linewidth=linewidth)

            # fit windows in grey
            ax.axvspan(pre_lower - event_time, pre_upper - event_time, color='grey', alpha=0.1)
            ax.axvspan(post_lower - event_time, post_upper - event_time, color='grey', alpha=0.1)

            ax.hlines(xmin=0, xmax=fit_post_wait, y=get("pre_limit"), linestyle=':', color=line.get_color(), linewidth=linewidth)
            ax.hlines(xmin=0, xmax=fit_post_wait, y=get("post_limit"), linestyle=':', color=line.get_color(), linewidth=linewidth)
            ax.vlines(x=fit_post_wait/2 + ii_col*5, ymin=get("pre_limit"), ymax=get("post_limit"),
                      linestyle='-', color=line.get_color(), linewidth=linewidth)
            break  # only the first replicate

        ax.axvline(0, color="black", linestyle="--", alpha=0.35)
        rel_conc = np.round(ftsz_concentration / row.concentration, 0)
        ax.set_title(f"Concentration: 1/{int(rel_conc):d} " + r"$(c_{\text{FtsZ}})$")
        ax.set_xlabel(r"time after $t_{\text{a}}$ (s)")
        ax.set_ylabel(r"$\hat{I}(t)$ (a.u.)")
        ax.legend(fontsize=8, handles=handles)

        path = ARGS.outdir / f"fluorescence_fit_{row.conc_label}.pdf"
        fig.savefig(path, dpi=300, bbox_inches='tight')
        plt.close(fig)
        print(f"wrote {path}")


def export_decreases(data_df: pd.DataFrame, data_dir: Path):
    """analyse_fluorescence.ipynb cell 9: normalised decrease (pre_limit - post_limit) / pre_limit per replicate."""
    n_replicates = max(len(replicate_columns(row.trace_df)) for row in data_df.itertuples())
    for row in data_df.itertuples(index=True):
        for ii_col in range(len(replicate_columns(row.trace_df))):
            pre_limit = getattr(row, f"pre_limit_{ii_col + 1}", None)
            post_limit = getattr(row, f"post_limit_{ii_col + 1}", None)
            if pre_limit is None or post_limit is None:
                print(f"Warning: Missing pre or post limit for replicate {ii_col + 1} in {row.file_name}. Skipping ratio calculation.")
                continue
            data_df.at[row.Index, f"limit_ratio_{ii_col + 1}"] = (pre_limit - post_limit) / pre_limit

    ratio_columns = [f"limit_ratio_{ii + 1}" for ii in range(n_replicates)]
    export_df = data_df[["concentration"] + ratio_columns]
    zero_concentration_row = pd.DataFrame({"concentration": [0.0], **{column: [0.0] for column in ratio_columns}})
    export_df = pd.concat([zero_concentration_row, export_df], ignore_index=True)
    path = data_dir / f"fluorescence_decrease_{ARGS.dataset}_fitted.csv"
    export_df.to_csv(path, index=False)
    print(f"wrote {path}")


def main():
    ARGS.outdir.mkdir(parents=True, exist_ok=True)
    data_dir = EXPERIMENTAL_DATA / ARGS.dataset
    data_df, has_background = load_traces(data_dir)
    fit_pre_addition(data_df, has_background)
    fit_post_addition(data_df)
    plot_fits(data_df)
    if ARGS.export_csv:
        export_decreases(data_df, data_dir)


if __name__ == "__main__":
    main()
