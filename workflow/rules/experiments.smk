# Experiments: write the run directories, collect the finished runs.

localrules: write_inputs, finish_experiment


checkpoint write_inputs:
    # A checkpoint: the run directories only exist after write_inputs.py has run, then they are found by globbing.
    # ancient: a newer write_inputs.py (e.g. touched by a git checkout or merge) does not rerun the checkpoint, which would
    # rewrite every cgc_input.json and so rerun every run. Regenerate on purpose: delete created.txt or --forcerun write_inputs.
    input:
        ancient(os.path.join(EXPERIMENTS_DIR, "{experiment}", "write_inputs.py")),
    output:
        touch(os.path.join(EXPERIMENTS_DIR, "{experiment}", "created.txt")),
    params:
        experiments_dir=EXPERIMENTS_DIR,
    log:
        os.path.join(EXPERIMENTS_DIR, "logs", "{experiment}", "write_inputs.log"),
    conda:
        "../../environment.yml"
    shell:
        # also check the written inputs like the solver will, so typos fail here instead of in every job
        "LOG=$(realpath -m {log}); (cd {params.experiments_dir:q} && python {wildcards.experiment}/write_inputs.py"
        " && python -m capped_filaments.input_keys check --quiet {wildcards.experiment}) > $LOG 2>&1"


def finished_runs(wildcards) -> list[str]:
    checkpoints.write_inputs.get(**wildcards)
    inputs = sorted(glob(experiment_path(wildcards.experiment, "*", "cgc_input.json")))
    return [os.path.join(os.path.dirname(path), "finished", "finished.txt") for path in inputs]


rule finish_experiment:
    input:
        finished_runs,
    output:
        touch(os.path.join(EXPERIMENTS_DIR, "{experiment}", "all_finished.txt")),
