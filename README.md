# Gillespie Solver for Treadmilling Filaments

Stochastic (Gillespie) simulations of capped, treadmilling filaments, developed between the [Šarić Lab](https://andelasaric.com/) and the [Loose Lab](https://looselab.ist.ac.at/).
A C++ solver (`cgcfilaments`) simulates the filaments, a Python package (`capped_filaments`) writes its inputs and evaluates its outputs, and a Snakemake workflow runs parameter sweeps on a SLURM cluster.

Full documentation: [`docs/`](docs/index.md) (rendered with MkDocs, see below).

## Reproducing the figures of the paper

This branch (`experiment-analysis/main`) holds the analysis of
[Ye, Wodaczek, Šarić, Loose, *Effective control of treadmilling filaments by plus-end capping*, bioRxiv (2026)](https://doi.org/10.64898/2026.11.22.768371):
one script per figure in `notebooks/`, the notebooks they were extracted from, and the input writers of the simulations in `experiments/<exp>/`.
Everything below the "Quickstart" heading describes the simulation code and applies here as well.

1. Set up the environment and the package (Quickstart steps 1–2). No figure needs the solver: the SI optimisation figure reuses the
   deposited run of the optimum (`experiments/optimise_mf_experimental_multitarget/optimum`); only `--rerun` simulates it again (step 3). LaTeX is optional (see `--no-prettyfig`).
2. Download the data from Zenodo (DOI follows with the release): one zip archive per experiment plus `experimental_data.zip` and
   `figures.zip`, which unpack into `experiments/` (simulation runs), `experimental_data/` (lab measurements, see "Experimental data" below)
   and `figures/` (the plotted values of every figure as CSV, not needed by the scripts). Check the downloads with `sha256sum -c SHA256SUMS`,
   unzip them all in one place (only the experiments of the figures you want are needed), then copy the contents of `experiments/` into `experiments/` and of `experimental_data/` into `experimental_data/` in the repository root
   (the same layout as the deposit; `figures/` is where the scripts write their output).
   The binary output of every run is compressed file by file; unpack it and check it against the checksums of the original files:
   `find experiments -name '*.bin.zst' -exec zstd -d --rm {} +`, then `sha256sum -c SHA256SUMS` in each experiment directory.
   If you keep the data elsewhere, edit `local_settings.json` (below).
3. Run the scripts from the repository root:

| Paper figure | Command | Data |
|---|---|---|
| Fig. 5b (snapshots) | `python notebooks/plot_filament_snapshots.py` | `experiments/mf_visualize` |
| Fig. 5c–f | `python notebooks/plot_xing_data_main_figures.py` | `experiments/mf_ncappers_caprate_multitarget_{cap,capseq_highseq,highseq,split}`, `experimental_data` |
| Movie S7 | `python notebooks/make_movie_s7.py` | `experiments/mf_visualize` |
| SI: observables | `python notebooks/plot_sifig_observables.py` | `experiments/mf_ncappers_caprate_multitarget_capseq_highseq` |
| SI: normalised fluorescence | `python notebooks/plot_sifig_normalised_fluorescence.py` | `experimental_data/FtsZ_L272E` |
| SI: optimisation, table of optimised parameters | `python notebooks/plot_sifig_optimisation.py` | `experiments/optimise_mf_experimental_multitarget` (incl. `optimum/`), `experimental_data` |
| SI: hyperparameter scan | `python notebooks/plot_sifig_hyperparam_scan.py` | `experiments/mf_pmfrac_onrate_meashyds_sonuc_setoff`, `experimental_data` |

Figures are written to `figures/<figure>/`, the folder names of the deposited `figures/` (`fig5/`, `fig5/b/`, `movie_s7/`, `sifig_observables/`,
`sifig_normalised_fluorescence/`, `sifig_optimisation/`, `sifig_hyperparam_scan/`); `--outdir` changes it. The notebooks write to `figures/notebooks/<notebook>/`.
Every script uses the paper's LaTeX style by default; `--no-prettyfig` draws the same figures with plain matplotlib and needs no LaTeX installation.
`--export-data` also writes the plotted values of every saved figure to `<figure name>.csv` next to it, or to `DIR/` with `--export-data DIR` (`plotting_utils.PlottedData`;
the `figures/` folder of the deposited data was made this way).
Schematics, experimental figures and the final panel layout were made outside this repository.

The simulation data was written by the solver before version 1.0.0 (output format 1), which
`capped_filaments.io` still reads. Rerunning an experiment (`experiments/<exp>/write_inputs.py` and the Snakemake workflow)
with this version gives statistically equivalent, not bit-identical, trajectories.

### Experimental data

`experimental_data/` holds the fluorescence measurements of the Loose lab, one pair of directories per protein variant and
condition (`FtsZ_L272E`, `SlmA{WT,R73D,BIS,R73DBIS}{Plus,Minus}DNA`):

| Path | Content | Made by |
|---|---|---|
| `<dataset>_raw/<c> uM/<replicate>.csv` | one measured trace per replicate (`Time (sec)`, `Fluorescence intensity`) at regulator concentration `<c>` µM | measurement (SlmA wt + DNA: split from the lab's spreadsheet, one sheet per concentration) |
| `<dataset>/fluorescence_vs_time_<ccccc>.csv` | the replicates of one concentration side by side (`;`-separated, first column time in s); `<ccccc>` is the concentration in µM × 10⁴, e.g. `01560` = 0.156 µM | "Data reshaping" in `analyse_fluorescence.ipynb` |
| `<dataset>/has_background.json` | per concentration and replicate: whether the trace ends with a background measurement, which is subtracted before the fit | by hand |
| `<dataset>/fluorescence_decrease_<dataset>_fitted.csv` | fitted steady-state decrease of the fluorescence, 1 − I_post/I_pre, per concentration (rows) and replicate (columns); first row: no regulator | `plot_sifig_normalised_fluorescence.py --dataset <dataset> --export-csv` (the fits of `analyse_fluorescence.ipynb`) |
| top level: `fluorescence_decrease_*_fitted.csv`, `half_recovery_times_*.csv` | the three datasets of Fig. 5 (SlmA R73D + DNA, FtsZ L272E, SlmA wt + DNA): copies of their fitted decreases and their FRAP half-recovery times | copied by hand |
| top level: `lifetime_probabilities_rad6.csv`, `dunajova_velocities.csv`, `dunajova_recovery_times.csv` | targets of the parameter fit: monomer lifetime distribution, and treadmilling speeds and half-recovery times of Dunajova et al. (Extended Data Fig. 1e/f) | – |

The steady-state decrease of every dataset was fitted from all of its raw replicates (`_raw` → reshaped traces → fit) and is reported
in the paper; the figures made in this repository use FtsZ L272E (SI, normalised fluorescence) and the three datasets of Fig. 5.
To refit a dataset: `python notebooks/plot_sifig_normalised_fluorescence.py --dataset <dataset> --export-csv`. This overwrites only
`<dataset>/fluorescence_decrease_<dataset>_fitted.csv`; copy it to the top level by hand if Fig. 5 should use it.
The deposited fits are the ones used in the paper. The SlmA fits (29 Aug 2026) were made with an earlier version of this fitting code:
the script reproduces the FtsZ L272E fit exactly and gives slightly different values for the SlmA datasets.

### `local_settings.json`

Machine-specific paths are set in `local_settings.json` in the repository root. Relative paths are relative to the repository root, `~` is expanded; a missing file or key means the default.

| Key | Default | Meaning |
|---|---|---|
| `experiments_dir` | `"experiments"` | experiment directories with the runs (`cgc_input.json`, `extra_parameters.json`, `evaluations/`) |
| `raw_data_dir` | `"experiments"` | a copy of `experiments_dir` with the raw `.bin` files, for runs that do not keep them next to their evaluations |
| `experimental_data_dir` | `"experimental_data"` | lab measurements |
| `figures_dir` | `"figures"` | output of the figure scripts and notebooks |
| `texlive_bin` | `"/usr/bin"` | directory with `lualatex`, put first on `PATH`; only used by the LaTeX style |
| `texmfvar`, `texmfconfig` | `null` | `TEXMFVAR` / `TEXMFCONFIG` of that TeX installation, if it needs them |

For example, with the evaluations in the repository, the raw files on a network drive and a TeX Live installation in your home directory:

```json
{
    "experiments_dir": "experiments",
    "raw_data_dir": "/mnt/storage/capped_filaments/experiments",
    "experimental_data_dir": "experimental_data",
    "figures_dir": "figures",
    "texlive_bin": "~/texlive/2026/bin/x86_64-linux",
    "texmfvar": null,
    "texmfconfig": null
}
```

To keep local edits out of `git status`: `git update-index --skip-worktree local_settings.json`.

## Quickstart

```bash
# 1. environment (nlohmann_json, numpy, pandas, matplotlib, snakemake, ...)
#    CMake >= 3.10 and a C++14 compiler come from the system.
#    Without conda, the solver needs nlohmann_json >= 3.2 (e.g. apt install nlohmann-json3-dev, brew install nlohmann-json)
conda env create -f environment.yml
conda activate capped_filaments

# 2. Python package, registers the `cgc_interface` command
pip install -e .

# 3. solver, ends up at build/cgcfilaments (the workflow expects it there)
snakemake --cores 4            # or by hand: cmake -S lib/cmake -B build && cmake --build build -j 4
```

Run one simulation in a fresh directory: the solver reads `cgc_input.json` and writes its output into the current directory.
(A ready-made multi-filament input is in [`docs/examples/multi_filament_input.json`](docs/examples/multi_filament_input.json).)

```bash
mkdir -p runs/example && cd runs/example
python - <<'EOF'
import json
from capped_filaments.parameters import MultiFilamentParameters

params = MultiFilamentParameters(
    addition_rate=44.0,        # k_on (1/s)
    dissociation_rate=7.03,    # k_off (1/s)
    hydrolysis_rate=34.3,      # k_hyd (1/s)
    poly_mono_fraction=757,    # K_nuc
    monomer_reservoir=1000,    # total FtsZ
    capper_reservoir=50,       # total regulators
    capping_rate=44.0 * 50 / 1000,
    sim_time=60.0,             # s
    print_interval=0.1,        # s
    frap_time=15.0,            # bleach every 15 s
    fluorescence_limits=[5],
    monomer_lifetimes=True,
)
with open("cgc_input.json", "w") as f:
    json.dump(params.to_dict(), f, indent=4)
EOF
../../build/cgcfilaments -in cgc_input.json > solver.log

# evaluations are written to ./evaluations/
cgc_interface calculate-statistics -d .
cgc_interface calculate-mf-distributions -d .
cgc_interface calculate-effective-rates -d .
cgc_interface evaluate-frap -d .
cgc_interface calculate-temporal-spreads -d .
```

This takes about a second. `evaluations/statistics.json` then holds the mean filament number, length and capper count.
For parameter sweeps, put a `write_inputs.py` that writes one run directory per parameter set into `experiments/<exp>/` and let the Snakemake workflow run and evaluate them: `snakemake --profile profiles/local --config experiments=<exp>` locally, `--profile profiles/slurm` on the cluster ([docs/workflow.md](docs/workflow.md)).

## Repository layout

- `lib/` – C++ solver. `lib/cmake/CMakeLists.txt` builds `cgcfilaments` and the C++ tests (`TestInstantiator`, run with `ctest`); see `lib/README.md` for debug builds.
- `src/capped_filaments/` – Python package: input parameter classes, readers for the binary output, evaluations, CLI `cgc_interface`, parameter optimisation.
- `workflow/`, `config/`, `profiles/` – the Snakemake workflow: builds `build/cgcfilaments`, runs every parameter set of an experiment (on SLURM with `profiles/slurm`) and evaluates the runs ([docs/workflow.md](docs/workflow.md)).
- `experiments/` – experiment directories (`<exp>/write_inputs.py`); their writers live on the `experiment-analysis/main` branch.
- `unittests/` – Python tests (`python -m unittest discover unittests`): output format, strict input keys, pure-Python reference solver.
- `docs/` – documentation.

## Branches

- `main` - solver (`lib`), Python package (`src`) and Snakemake workflow.
- `experiment-analysis/main` - `main` plus everything needed for the paper figures: notebooks and figure scripts in `notebooks/`, the writers of the paper runs in `experiments/<exp>/`. The release tags are on this branch.

Merges only go from `main` into `experiment-analysis/main`, never back: changes to `lib/`, `src/` or the Snakemake files are made on `main` (or a branch off it) and then merged.

## Documentation

The pages in `docs/` are plain Markdown and readable on GitHub. The site adds the Python API reference, generated from the docstrings (`docs/python-api.md`). To build and browse it:

```bash
pip install "mkdocs<2" mkdocs-material "mkdocstrings[python]"   # Material does not support MkDocs 2
mkdocs serve                    # or: mkdocs build --strict, which fails on broken links and docstring problems
```

The C++ classes are documented with `///` comments in the headers in `lib/gillespie_solver/`; [docs/developer/](docs/developer/solver.md) gives the overview and the checklists for extending the solver.

## Citation

If you use this code, please cite

> X. Ye, F. Wodaczek, A. Šarić, M. Loose. *Effective control of treadmilling filaments by plus-end capping.* bioRxiv (2026). [doi:10.64898/2026.11.22.768371](https://doi.org/10.64898/2026.11.22.768371)

Citation metadata for the software: [`CITATION.cff`](CITATION.cff).

## License

Apache License 2.0, see [`LICENSE`](LICENSE).
