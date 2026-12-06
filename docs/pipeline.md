# Pipeline

From a parameter sweep to plots:

```
experiments/<exp>/write_inputs.py            Python, uses capped_filaments.cgc_interface.*Parameters
        │  writes one run directory per parameter set
        ▼
experiments/<exp>/<run>/cgc_input.json
        │  build/cgcfilaments -in cgc_input.json        (run inside the run directory)
        ▼
experiments/<exp>/<run>/gillespie_*.bin               raw binary streams
        │  cgc_interface <command> -d <run>              (capped_filaments.cgc_interface.CGCAnalysis)
        ▼
experiments/<exp>/<run>/evaluations/*.csv|json
        │  CGCAnalysisUtilities.load_evaluations(<run>)
        ▼
notebooks / figure scripts                            (experiment-analysis/main branch)
```

The Snakemake workflow ([workflow.md](workflow.md)) runs the middle three steps for every run directory of an experiment.
The optimisation code (`capped_filaments.optimize`) runs the solver in a loop instead, see below.

## No bindings: files are the interface

Python and C++ are not linked. The only coupling is:

1. **Input.** A parameter class (`SingleFilamentParameters`, `MultiFilamentParameters`, `EquilibriumFilamentParameters`) is turned into a dict with `to_dict()`, which drops every field that is `None`, and written as `cgc_input.json`. Keys missing from the JSON get the solver's default. The allowed keys are defined once, in `src/capped_filaments/input_keys.json`: the solver embeds that file and refuses an input with unknown keys, wrong types or missing required keys, and `to_dict()` applies the same check.
2. **Process.** `cgcfilaments -in <file>` (default `cgc_input.json`) runs in the current working directory and writes all output files there. It prints progress to stdout and exits with a non-zero code if the input is invalid or a reaction fails.
3. **Output.** The binary files are flat streams without a header; `output_format.json` next to them gives the dtype of each. `capped_filaments.io` reads them with those dtypes (and older runs with a fixed legacy table).

Both sides must agree on key names and on dtypes. All keys and files are listed in [interface.md](interface.md).


## Experiment and run directories

- An **experiment** is a directory `experiments/<exp>/` with a `write_inputs.py` that creates one **run directory** per parameter set, each containing a `cgc_input.json`. By convention the prefix of `<exp>` says which solver mode it uses: `sf_` single filament, `mf_` multi filament, `ef_` equilibrium filament, `optimise_` parameter optimisation. The workflow does not rely on the prefix: it reads the run mode from each `cgc_input.json`.
- `write_inputs.py` may also write an `extra_parameters.json` per run with sweep variables that are not solver inputs (for example a capping multiplier). Analysis code reads it next to `cgc_input.json`.
- Run outputs are git-ignored (`*.bin`, `*.json`, `*.txt`, `evaluations/`). Only the scripts are versioned, and the writers of the paper runs live on the `experiment-analysis/main` branch, not on `main`.
- The workflow builds the solver at `<repo>/build/cgcfilaments` and expects run directories directly below the experiment directory (`<experiments_dir>/<exp>/<run>/cgc_input.json`); `experiments_dir` defaults to `experiments/` and can point anywhere, see [workflow.md](workflow.md). Each run directory gets `solver_commit.txt` with the solver version that wrote it.

## Evaluations

`cgc_interface` (installed with the package) computes summary data from the binary output of one run and writes it to `<run>/evaluations/`:

| Command | Reads | Writes |
|---|---|---|
| `calculate-statistics` | lengths, cappers, sequestered | `statistics.json`: mean/std filament number, mean length, monomers in filaments of length ≥ 2, cappers, sequestered complexes |
| `calculate-mf-distributions` | lengths | `length_hist.csv`, `length_bin_edges.csv`, `polymer_hist.csv`, `polymer_bin_edges.csv` (density-normalised) |
| `calculate-effective-rates [-n N]` | time steps, reaction ids | `effective_rates.csv`: per reaction id, 1 / mean waiting time between firings (last `N` reactions if given) |
| `evaluate-frap` | FRAP files, `cgc_input.json` | `half_recovery_times.csv` and `half_recovery_times<L>.csv` per fluorescence limit `L` (columns `frap_time,half_recovery_time`) |
| `calculate-temporal-spreads` | lengths, steps, reactions, FRAP, `half_recovery_times.csv` | `temporal_spreads.json`: steady-state fluctuations over the second half of the run |

All commands take `-d <run directory>` and write their files by default; `--no-dump` computes without writing. `CGCAnalysisUtilities.load_evaluations(<run>)` reads everything in `evaluations/` back into one dict for analysis code.

The package is split into `parameters.py` (input classes), `io.py` (binary readers, output format) and `cgc_interface.py` (evaluations and CLI; still re-exports the parameter classes). All are documented in the [Python API](python-api.md).

> **May change:** the evaluations and the CLI may be split further.

## Optimisation

`capped_filaments.optimize.CGCOptimizer` writes a `cgc_input.json` into a scratch directory, runs `build/cgcfilaments` there with `subprocess`, and scores the output against targets.
`KBOptimizer` fits monomer lifetime distributions, `MultiTargetOptimizer` adds treadmilling speed and FRAP recovery targets, and `SPSA` is a stochastic optimiser. The optimisation scripts drive these with `bayes_opt` (package `bayesian-optimization`).

## Pure-Python reference solver

`src/capped_filaments/{gillespie_solver,reactions,rate_calculators}.py` is a separate, small Gillespie implementation in pure Python with the same class names as the C++ code. It is not used by the C++ path; it is a prototype, tested in `unittests/`.
