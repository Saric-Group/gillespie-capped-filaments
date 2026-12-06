# Gillespie Solver for Treadmilling Filaments

Stochastic (Gillespie) simulations of capped, treadmilling filaments, developed between the [Šarić Lab](https://andelasaric.com/) and the [Loose Lab](https://looselab.ist.ac.at/).
A C++ solver (`cgcfilaments`) simulates the filaments, a Python package (`capped_filaments`) writes its inputs and evaluates its outputs, and a Snakemake workflow runs parameter sweeps on a SLURM cluster.

Full documentation: [`docs/`](docs/index.md) (rendered with MkDocs, see below).

## Quickstart

```bash
# 1. environment (nlohmann_json, numpy, pandas, matplotlib, snakemake, ...)
#    CMake >= 3.10 and a C++14 compiler come from the system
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
- `experiments/` – experiment directories (`<exp>/write_inputs.py`); their writers live on the `experiment-analysis/*` branches.
- `unittests/` – Python tests (`python -m unittest discover unittests`): output format, strict input keys, pure-Python reference solver.
- `docs/` – documentation.

## Branches

- `main` - solver (`lib`), Python package (`src`) and Snakemake workflow only. All changes to these go here (or to a feature branch off `main`).
- `experiment-analysis/main` - everything needed for the paper figures: notebooks and figure scripts in `notebooks/`, the writers of the paper runs in `experiments/<exp>/`.
- `experiment-analysis/extra` - all other notebooks and experiment writers.

Merges only go from `main` into the `experiment-analysis/*` branches, never back. Do not edit `lib/`, `src/` or the Snakemake files on an analysis branch.
Feature branches may carry temporary test experiments, but these are removed before merging into `main`.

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
