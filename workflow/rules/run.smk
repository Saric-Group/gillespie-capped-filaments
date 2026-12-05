# One solver run per run directory, for every run mode.

rule run_solver:
    input:
        parameters=run_path("cgc_input.json"),
        # ancient: the binary must exist, but rebuilding it does not rerun finished runs
        solver=ancient(SOLVER),
        commit=ancient(SOLVER_COMMIT),
    output:
        touch(run_path("gillespie.finished")),
    params:
        run_dir=run_path(),
        solver=os.path.abspath(SOLVER),
    log:
        log_path("run"),
    threads: 1
    resources:
        runtime=1440,  # minutes
        mem_mb=2000,
    shell:
        # solver_commit.txt records which solver version wrote the run
        "LOG=$(realpath -m {log}); cp {input.commit:q} {params.run_dir:q}/solver_commit.txt"
        " && cd {params.run_dir:q} && {params.solver:q} -in cgc_input.json > $LOG 2>&1"
