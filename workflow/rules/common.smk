# Configuration and helpers shared by all rules.
import json
import os
from glob import glob
from pathlib import Path

EXPERIMENTS_DIR = str(config.get("experiments_dir", "experiments")).rstrip("/")
SOLVER = str(config.get("solver", "build/cgcfilaments"))
SOLVER_COMMIT = SOLVER + ".commit"

EVALUATION_OUTPUTS = {  # evaluation name: files it writes to <run>/evaluations/
    "statistics": ["statistics.json"],
    "distributions": ["polymer_hist.csv", "polymer_bin_edges.csv", "length_bin_edges.csv", "length_hist.csv"],
    "effective_rates": ["effective_rates.csv"],
    "frap": ["half_recovery_times.csv"],
    "temporal_spreads": ["temporal_spreads.json"],
}
FRAP_EVALUATIONS = {"frap"}  # need frap_time > 0

wildcard_constraints:
    experiment=r"[^/]+",
    run=r"[^/]+",


def requested_experiments() -> list[str]:
    """Experiment names from the config: experiments (list or single name); old names experiment_directory(ies)."""
    experiments = config.get("experiments") or config.get("experiment_directories") or config.get("experiment_directory") or []
    if isinstance(experiments, str):
        experiments = [experiments]
    return list(experiments)


def experiment_path(experiment: str, *parts: str) -> str:
    return os.path.join(EXPERIMENTS_DIR, experiment, *parts)


def run_path(*parts: str) -> str:
    """Path pattern inside a run directory, with the wildcards {experiment} and {run}."""
    return os.path.join(EXPERIMENTS_DIR, "{experiment}", "{run}", *parts)


def log_path(name: str) -> str:
    return os.path.join(EXPERIMENTS_DIR, "logs", "{experiment}", "{run}_" + name + ".log")


def run_input(wildcards) -> dict:
    return json.loads(Path(experiment_path(wildcards.experiment, wildcards.run, "cgc_input.json")).read_text())


def evaluations_of_run(wildcards) -> list[str]:
    """Names of the evaluations of one run: config evaluations[run_mode], without FRAP ones if frap_time is 0."""
    parameters = run_input(wildcards)
    run_mode = parameters.get("run_mode")
    if run_mode not in config["evaluations"]:
        raise ValueError(f"{experiment_path(wildcards.experiment, wildcards.run)}: no evaluations configured for "
                         f"run_mode '{run_mode}' (config/config.yaml: evaluations)")
    names = list(config["evaluations"][run_mode])
    if not parameters.get("frap_time", 0) > 0:
        names = [name for name in names if name not in FRAP_EVALUATIONS]
    return names


def evaluation_files(wildcards) -> list[str]:
    return [experiment_path(wildcards.experiment, wildcards.run, "evaluations", file)
            for name in evaluations_of_run(wildcards) for file in EVALUATION_OUTPUTS[name]]
