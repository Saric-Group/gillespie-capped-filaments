# Evaluations of a finished run (cgc_interface commands, docs/pipeline.md). Which ones a run gets is set per run mode
# in config/config.yaml (evaluations); finished/finished.txt marks a run whose evaluations are complete.

localrules: finish_run


rule statistics:
    input:
        run_path("gillespie.finished"),
    output:
        run_path("evaluations", "statistics.json"),
    params:
        run_dir=run_path(),
    log:
        log_path("statistics"),
    resources:
        mem_mb=10000,
    conda:
        "../../environment.yml"
    shell:
        "cgc_interface calculate-statistics -d {params.run_dir:q} > {log} 2>&1"


rule distributions:
    input:
        run_path("gillespie.finished"),
    output:
        [run_path("evaluations", file) for file in EVALUATION_OUTPUTS["distributions"]],
    params:
        run_dir=run_path(),
    log:
        log_path("distributions"),
    resources:
        mem_mb=10000,
    conda:
        "../../environment.yml"
    shell:
        "cgc_interface calculate-mf-distributions -d {params.run_dir:q} -v > {log} 2>&1"


rule effective_rates:
    input:
        run_path("gillespie.finished"),
    output:
        run_path("evaluations", "effective_rates.csv"),
    params:
        run_dir=run_path(),
        n_last=config.get("effective_rates_n_last", 100000),
    log:
        log_path("effective_rates"),
    resources:
        mem_mb=10000,
    conda:
        "../../environment.yml"
    shell:
        "cgc_interface calculate-effective-rates -n {params.n_last} -d {params.run_dir:q} > {log} 2>&1"


rule evaluate_frap:
    input:
        run_path("gillespie.finished"),
    output:
        run_path("evaluations", "half_recovery_times.csv"),
    params:
        run_dir=run_path(),
    log:
        log_path("evaluate_frap"),
    resources:
        mem_mb=10000,
    conda:
        "../../environment.yml"
    shell:
        "cgc_interface evaluate-frap -d {params.run_dir:q} -v > {log} 2>&1"


def temporal_spreads_inputs(wildcards) -> list[str]:
    # the FRAP window uses the half recovery times, so wait for evaluate_frap in FRAP runs
    inputs = [experiment_path(wildcards.experiment, wildcards.run, "gillespie.finished")]
    if "frap" in evaluations_of_run(wildcards):
        inputs.append(experiment_path(wildcards.experiment, wildcards.run, "evaluations", "half_recovery_times.csv"))
    return inputs


rule temporal_spreads:
    # spread over time (steady-state fluctuations) of the evaluated quantities, used as error bands
    input:
        temporal_spreads_inputs,
    output:
        run_path("evaluations", "temporal_spreads.json"),
    params:
        run_dir=run_path(),
    log:
        log_path("temporal_spreads"),
    resources:
        mem_mb=10000,
    conda:
        "../../environment.yml"
    shell:
        "cgc_interface calculate-temporal-spreads -d {params.run_dir:q} > {log} 2>&1"


rule finish_run:
    input:
        run_path("gillespie.finished"),
        evaluation_files,
    output:
        touch(run_path("finished", "finished.txt")),
