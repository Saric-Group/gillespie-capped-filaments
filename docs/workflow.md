# Workflow: running experiments with Snakemake

One Snakemake workflow, in the standard layout, run from the repository root. It builds the solver, writes the run directories of an experiment, runs the solver once per run directory and evaluates every run.

| Path | Content |
|---|---|
| `workflow/Snakefile` | entry point (Snakemake finds it from the repository root); target `all` |
| `workflow/rules/build.smk` | `build_solver` |
| `workflow/rules/experiments.smk` | `write_inputs` (checkpoint), `finish_experiment` |
| `workflow/rules/run.smk` | `run_solver` |
| `workflow/rules/evaluate.smk` | `statistics`, `distributions`, `effective_rates`, `evaluate_frap`, `temporal_spreads`, `finish_run` |
| `workflow/rules/common.smk` | configuration, paths, which evaluations a run gets |
| `config/config.yaml` | default configuration (experiments directory, experiments, evaluations per run mode) |
| `profiles/slurm/config.yaml` | cluster profile: SLURM executor, resources, retries |
| `profiles/local/config.yaml` | the same without SLURM, 4 local cores |

## Before you start

- Check out the branch that has the experiment's `write_inputs.py`: the paper runs are on `experiment-analysis/main`, other experiments on `experiment-analysis/extra` or on a feature branch. The workflow files come from `main` and are the same on every branch.
- `conda activate capped_filaments` and `pip install -e .`. The profiles set `use-conda: false`, so every job uses the active environment and needs the `cgc_interface` command.
- Run every command below from the repository root.

## 1. Build the solver

```bash
snakemake --cores 4
```

Without experiments, the default target only builds `build/cgcfilaments` (rule `build_solver`, CMake into `build/`, log in `logs/build_solver.log`). It also writes `build/cgcfilaments.commit`: the git commit of the sources, with `-dirty` if `lib/` or the key definition had uncommitted changes.

The build reruns when any file under `lib/` (`*.cpp`, `*.h`, `*.in`, `CMakeLists.txt`) or `src/capped_filaments/input_keys.json` is newer than the binary, for example after a pull, a branch switch or an edit. This also works in git worktrees. Extra CMake options go into `cmake_args` in the config, e.g. `--config cmake_args=-DCMAKE_BUILD_TYPE=Release` (default: none, as for the paper runs).

You never have to build by hand before running an experiment: the run rule depends on the binary. A binary built by hand as in the README has no `.commit` file, so the rule rebuilds it once.

## 2. Run an experiment

On the cluster:

```bash
snakemake --profile profiles/slurm --config experiments='[<exp>]'
```

`<exp>` is the name of a directory under `experiments/` that contains a `write_inputs.py`, for example `mf_ncappers_caprate_multitarget_cap`. Several experiments: `experiments='[<exp1>,<exp2>]'`; a single one can also be written `experiments=<exp>`. Experiments in another directory (for example directly on the cluster storage): add `experiments_dir=/path/to/experiments`.

Snakemake itself must keep running while the jobs run. Start it detached on a login node and log to a file:

```bash
mkdir -p logs
setsid nohup snakemake --profile profiles/slurm --config experiments='[<exp>]' > logs/snakemake_<exp>.log 2>&1 &
```

Without SLURM (laptop, or a small test on a node), use the local profile, which runs up to 4 jobs at a time:

```bash
snakemake --profile profiles/local --config experiments='[<exp>]'
```

Add `-n` to any command for a dry run that lists the jobs without running them.

## What the rules do

For experiment `<exp>` with run directories `<run>` (all paths below `experiments_dir`):

| Rule | Input | Output | Command |
|---|---|---|---|
| `build_solver` (local) | sources in `lib/`, `input_keys.json` | `build/cgcfilaments`, `build/cgcfilaments.commit` | CMake |
| `write_inputs` (checkpoint, local) | `<exp>/write_inputs.py` | `<exp>/created.txt`, every `<exp>/<run>/cgc_input.json` | `python <exp>/write_inputs.py` in `experiments_dir`, then `python -m capped_filaments.input_keys check <exp>` |
| `run_solver` | `<run>/cgc_input.json`, the solver | `<run>/gillespie.finished` (plus all output files of the run), `<run>/solver_commit.txt` | `cgcfilaments -in cgc_input.json` inside `<run>` |
| `statistics` | `gillespie.finished` | `evaluations/statistics.json` | `cgc_interface calculate-statistics` |
| `distributions` | `gillespie.finished` | `evaluations/{length,polymer}_{hist,bin_edges}.csv` | `cgc_interface calculate-mf-distributions` |
| `effective_rates` | `gillespie.finished` | `evaluations/effective_rates.csv` | `cgc_interface calculate-effective-rates -n 100000` |
| `evaluate_frap` | `gillespie.finished` | `evaluations/half_recovery_times.csv` | `cgc_interface evaluate-frap` |
| `temporal_spreads` | `gillespie.finished` (and `half_recovery_times.csv` in FRAP runs) | `evaluations/temporal_spreads.json` | `cgc_interface calculate-temporal-spreads` |
| `finish_run` (local) | the evaluations of `<run>` | `<run>/finished/finished.txt` | marker |
| `finish_experiment` (local) | every `<run>/finished/finished.txt` | `<exp>/all_finished.txt` | marker |

```
write_inputs.py ──write_inputs──▶ <run>/cgc_input.json ──run_solver──▶ <run>/gillespie.finished
build_solver ──▶ build/cgcfilaments ──────────────────────────┘               │
                                    statistics, distributions, effective_rates, evaluate_frap, temporal_spreads
                                                                              ▼
                                  <run>/finished/finished.txt ──finish_experiment──▶ <exp>/all_finished.txt
```

`write_inputs` is a checkpoint because the run directories only exist after `write_inputs.py` has run; Snakemake then finds them by globbing `<exp>/*/cgc_input.json`. It also checks every written input against the key definition (see [interface.md](interface.md#input-cgc_inputjson)), so a misspelled key stops the experiment before any job is submitted; the messages are in the rule's log.

Local rules (marked above) run inside the Snakemake process, not as SLURM jobs. Logs: `logs/build_solver.log` in the repository, and `<experiments_dir>/logs/<exp>/` for everything else (`write_inputs.log`, `<run>_run.log` with the solver's output, `<run>_<evaluation>.log`).

### Which evaluations a run gets

The run mode in each run's `cgc_input.json` selects its evaluations, from `evaluations` in `config/config.yaml`:

| `run_mode` | Evaluations |
|---|---|
| `multi_filament` | statistics, distributions, effective_rates, frap, temporal_spreads |
| `equilibrium_filament` | statistics, distributions, effective_rates, frap |
| `single_filament` | none (only the run) |

`frap` is dropped for runs with `frap_time` 0 or unset, and `temporal_spreads` then skips its FRAP part. So one experiment may mix run modes and FRAP and non-FRAP runs, and the experiment name no longer has to start with `mf_`. To change the set, edit the config or override it, e.g. `--config 'evaluations={multi_filament: [statistics]}'`.

## Rerunning

Snakemake decides what to run from the files and markers (`created.txt`, `gillespie.finished`, `evaluations/*`, `finished/finished.txt`, `all_finished.txt`) and their modification times; the profiles set `rerun-triggers: mtime`, so editing a rule or the config does not rerun finished work.

- **Redo a step:** delete its output or marker, or use `--forcerun <rule>` (with `--forcerun run_solver`, everything downstream reruns too).
- **Add runs to an experiment, or change its inputs:** edit `write_inputs.py`, then delete `<exp>/created.txt` (or add `--forcerun write_inputs`). Editing the script alone does not rerun it: its input is marked `ancient`, so that a git checkout or merge that touches the file cannot rewrite every `cgc_input.json` and rerun the whole experiment. After the writer has run, every run whose `cgc_input.json` is newer than its outputs reruns; writers that rewrite all inputs therefore rerun all runs.
- **New solver version:** rebuilding the binary does **not** rerun finished runs (the run rule uses the binary as an `ancient` input). To rerun an experiment with the new solver, delete its runs' `gillespie.finished` or use `--forcerun run_solver`. `solver_commit.txt` in each run directory shows which version wrote it.
- **Failed or killed jobs:** `rerun-incomplete` and up to 3 retries per job are set in the profiles; `keep-going` lets the other runs finish. A run whose input the solver refuses fails at once with `Input error:` lines in `<run>_run.log`. An occasional failure with `FileNotFoundError: ... .snakemake/iocache/latest.pkl` in the SLURM log is a Snakemake race between job steps that start at the same moment; the retry succeeds.

Experiments written by the old workflow (before December 2026: `experiments/snakefile.smk`) use the same markers and file names, so the new workflow treats their finished runs as done.

## Cluster profile

`profiles/slurm/config.yaml`: executor `slurm`, partition `defaultp`, 1 CPU per job, 2000 MB (evaluations request 10000 MB), runtime up to one day, at most 100 jobs submitted at the same time, `latency-wait: 120` for the shared file system, `keep-going`, 3 retries. Adjust the partition and limits there if your cluster differs. Resources of single rules (`mem_mb`, `runtime`) are set in the rule files.

The SLURM commands (`sbatch`, `squeue`, `sacctmgr`) must be on the `PATH` of the shell that starts Snakemake; on the ISTA cluster they are in `/opt/slurm/bin`, which a login shell has but a plain `ssh host command` does not. Without them Snakemake hangs at `No SLURM account given, trying to guess`. Setting `slurm_account` under `default-resources` skips the guess.

`use-conda: false`: the jobs use the environment active when Snakemake starts (SLURM passes it on). The rules still name `environment.yml`, so `--use-conda` would create that environment for the jobs, but this has not been tested.

## Running Snakemake as a SLURM job

Instead of keeping Snakemake running on a login node, submit it as a job of its own; it then submits the run jobs from there:

```bash
sbatch --time=2-00:00:00 --mem=4G --cpus-per-task=1 --output=logs/snakemake_%j.log --wrap \
    "snakemake --profile profiles/slurm --config experiments='[<exp>]'"
```

Activate the environment before `sbatch`, or load it inside `--wrap`.

## Data

Raw `.bin` files can be tens of GB per experiment. They stay on the cluster storage and are git-ignored, as are the evaluations. Copying `evaluations/` alone is enough for most plots; scripts that need raw files read them from the cluster storage.

To see the rule graph: `snakemake --config experiments='[<exp>]' --rulegraph | dot -Tsvg > rulegraph.svg`.
