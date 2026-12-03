# Workflow: running experiments with Snakemake

Two Snakemake files:

- `Snakefile` (repository root) builds the solver.
- `experiments/snakefile.smk` runs all parameter sets of an experiment and their evaluations, on SLURM via the profile `experiments/snake_profiles.yml`.

> **May change:** the two files will be merged into one workflow in the standard Snakemake layout (`workflow/Snakefile`, `workflow/rules/`, `config/`, `profiles/`), and the run rules will then depend on the solver build. Until then, build first and then run.

## Before you start

- Check out the branch that has the experiment's `write_inputs.py`: the paper runs are on `experiment-analysis/main`, other experiments on `experiment-analysis/extra` or on a feature branch. The workflow files themselves come from `main` and are the same on every branch.
- `conda activate capped_filaments` and `pip install -e .` (the profile sets `use-conda: false`, so jobs use the active environment and need the `cgc_interface` command).
- Build the solver (next section). The run rule calls `<repo>/build/cgcfilaments`.

## 1. Build the solver

From the repository root:

```bash
snakemake --cores 4 build/cgcfilaments
```

The rule `build_cgcfilaments` runs CMake into `build/` and writes the current commit to `build/cgcfilaments.commit`, so you can check which solver version produced a run. It reruns whenever the git HEAD changes (branch switch, pull, commit). The log goes to `logs/build_cgcfilaments.log`. Building by hand as in the README gives the same binary, without the commit file. If a hand-built `build/cgcfilaments` exists, Snakemake treats it as up to date; delete `build/` once to switch to the rule.

## 2. Run an experiment

```bash
cd experiments
snakemake --profile snake_profiles.yml -s snakefile.smk --config experiment_directory=<exp>
```

`<exp>` is the directory name under `experiments/`, for example `mf_ncappers_caprate_multitarget_cap`. Several experiments: `--config 'experiment_directories=["<exp1>","<exp2>"]'`.

Snakemake itself must keep running while the jobs run. On the cluster, start it detached on a login node and log to a file:

```bash
setsid nohup snakemake --profile snake_profiles.yml -s snakefile.smk \
    --config experiment_directory=<exp> > logs/snakemake_<exp>.log 2>&1 &
```

`snake_slurm.sh` is an example of starting the workflow as a SLURM job instead. For a small test without SLURM, drop the profile and give cores: `snakemake -s snakefile.smk --cores 4 --config experiment_directory=<exp>`.

## What the rules do

For experiment `<exp>` with run directories `<run>`:

| Rule | Input | Output | Command |
|---|---|---|---|
| `make_experiment_directories` (checkpoint) | `<exp>/write_inputs.py` | `<exp>/created.txt`, all `<exp>/<run>/cgc_input.json` | `python write_inputs.py` |
| `run_single_multifilament` | `<run>/cgc_input.json` | all `gillespie_*.bin` (including FRAP and lifetimes), `<run>/gillespie.finished` | `cgcfilaments -in cgc_input.json` inside `<run>` |
| `statistics` | lengths | `evaluations/statistics.json` | `cgc_interface calculate-statistics` |
| `distributions` | lengths | `evaluations/{length,polymer}_{hist,bin_edges}.csv` | `cgc_interface calculate-mf-distributions` |
| `effective_rates` | steps, reactions | `evaluations/effective_rates.csv` | `cgc_interface calculate-effective-rates -n 100000` |
| `evaluate_frap` | FRAP files | `evaluations/half_recovery_times.csv` | `cgc_interface evaluate-frap` |
| `temporal_spreads` | the above | `evaluations/temporal_spreads.json` | `cgc_interface calculate-temporal-spreads` |
| `aggregate_evaluations` | all evaluations of `<run>` | `<run>/finished/finished.txt` | marker |
| `finish_experiment` | every `<run>/finished/finished.txt` | `<exp>/all_finished.txt` | marker |

The checkpoint is needed because the run directories only exist after `write_inputs.py` has run; Snakemake then finds them by globbing `<exp>/*/cgc_input.json`.
Rule logs go to `experiments/logs/<exp>/`.

**Restrictions of the current rules:**

- The run and evaluation rules only match experiment directories whose name starts with `mf_` (multi-filament runs).
- They expect FRAP output, so every run needs `frap_time > 0` (a FRAP run always also writes the lifetime file).

> **May change:** run rules per run mode, and outputs that depend on the run's settings instead of assuming FRAP.

## Rerunning

Snakemake decides what to run from the output files and the markers (`created.txt`, `gillespie.finished`, `finished/finished.txt`, `all_finished.txt`). To redo a step, delete its outputs or marker, or use `--forcerun <rule>`. To add runs to an experiment, change `write_inputs.py` and delete `<exp>/created.txt`. The profile already sets `rerun-incomplete` and up to 5 retries per job.

## Cluster profile

`experiments/snake_profiles.yml`: executor `slurm`, partition `defaultp`, 1 CPU and 2000 MB per job (evaluations request 10000 MB), runtime up to one day, at most 100 jobs submitted, `latency-wait: 120` for the shared file system. Adjust the partition and limits there if your cluster differs.

## Data

Raw `.bin` files can be tens of GB per experiment. They stay on the cluster storage and are git-ignored, as are the evaluations. Copying `evaluations/` alone is enough for most plots; scripts that need raw files read them from the cluster storage.

To see the rule graph: `snakemake -s snakefile.smk --config experiment_directory=<exp> --rulegraph | dot -Tsvg > rulegraph.svg`.
