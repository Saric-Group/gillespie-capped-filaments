def experiment_directories():
    directories = config.get("experiment_directory", config.get("experiment_directories"))
    if directories is None:
        raise ValueError("config must define experiment_directory or experiment_directories")
    if isinstance(directories, str):
        return [directories]
    return list(directories)


rule all:
    # for now, this will create experiment directories and run all
    input:
        expand("{experiment}/all_finished.txt", experiment=experiment_directories())
    conda:
        "../environment.yml"        

checkpoint make_experiment_directories:
    # this is a checkpoint because it creates the run directories for each experiment
    # which are needed to determine the input files for the downstream rules
    # checkpoint because this tells snakemake to wait until the directories are created 
    # before trying to discover input files for downstream rules
    input:
        "{experiment}/write_inputs.py"
    output:
        touch("{experiment}/created.txt")
    log:
        "logs/{experiment}/make_experiment_directories.log" 
    threads: 1
    resources:
        mem_mb=2000
    shell:
        "python {input} > {log} 2>&1; sync"

def expected_outputs(wildcards):
    """Run the checkpoint to generate run directories and return
    a list of finished.txt files for that experiment."""
    # After checkpoint runs, discover run directories that have finished
    checkpoints.make_experiment_directories.get(**wildcards).output
    
    import glob, os
    pattern = os.path.join("{}".format(wildcards.experiment), "*", "cgc_input.json")    
    outputs = sorted(glob.glob(pattern))
    outputs = [output.replace("cgc_input.json", "finished/finished.txt") for output in outputs]

    # write to static file for debugging
    # with open("expected_outputs.txt", "w") as f:
    #     for output in outputs:
    #         f.write(output + "\n")

    return outputs

rule run_single_multifilament:
    # at some point write input dependendent rules
    # for whether or not FRAP and lifetimes are being calculated
    # here assume they are
    input:
        "mf_{experiment}/{run_directory}/cgc_input.json"
    output:
        "mf_{experiment}/{run_directory}/gillespie_timesteps.bin",
        "mf_{experiment}/{run_directory}/gillespie_process.bin",
        "mf_{experiment}/{run_directory}/gillespie_interval_times.bin",
        "mf_{experiment}/{run_directory}/gillespie_lengths.bin",
        "mf_{experiment}/{run_directory}/gillespie_frap.bin",
        "mf_{experiment}/{run_directory}/gillespie_frap_times.bin",
        "mf_{experiment}/{run_directory}/gillespie_monomer_lifetimes.bin",
        touch("mf_{experiment}/{run_directory}/gillespie.finished")
    params:
        change_dir = "mf_{experiment}/{run_directory}"
    threads: 1
    resources:
        max_runtime=1440, # in minutes, a day
        mem_mb=2000
    shell:
        "cd {params.change_dir}; ../../../build/cgcfilaments -in cgc_input.json; sync"

rule statistics:
    input:
        "mf_{experiment}/{run_directory}/gillespie.finished",
        "mf_{experiment}/{run_directory}/gillespie_timesteps.bin",
        "mf_{experiment}/{run_directory}/gillespie_lengths.bin"
    output:
        "mf_{experiment}/{run_directory}/evaluations/statistics.json"
    log:
        "logs/mf_{experiment}/{run_directory}_statistics.log"
    # group: "analysis"
    threads: 1
    resources:
        mem_mb=10000
    shell:
        "cgc_interface calculate-statistics -d mf_{wildcards.experiment}/{wildcards.run_directory} > {log} 2>&1; sync"


rule distributions:
    input:
        "mf_{experiment}/{run_directory}/gillespie.finished",
        "mf_{experiment}/{run_directory}/gillespie_timesteps.bin",
        "mf_{experiment}/{run_directory}/gillespie_lengths.bin"
    output:
        "mf_{experiment}/{run_directory}/evaluations/polymer_hist.csv",
        "mf_{experiment}/{run_directory}/evaluations/polymer_bin_edges.csv",
        "mf_{experiment}/{run_directory}/evaluations/length_bin_edges.csv",
        "mf_{experiment}/{run_directory}/evaluations/length_hist.csv"
    log:
        "logs/mf_{experiment}/{run_directory}_distributions.log"
    # group: "analysis"
    threads: 1
    resources:
        mem_mb=10000
    conda:
        "../environment.yml"
    shell:
        "cgc_interface calculate-mf-distributions -d mf_{wildcards.experiment}/{wildcards.run_directory} -v > {log} 2>&1; sync"

rule effective_rates:
    input:
        "mf_{experiment}/{run_directory}/gillespie.finished",
        "mf_{experiment}/{run_directory}/gillespie_timesteps.bin",
        "mf_{experiment}/{run_directory}/gillespie_process.bin"
    output:
        "mf_{experiment}/{run_directory}/evaluations/effective_rates.csv"
    log:
        "logs/mf_{experiment}/{run_directory}_effective_rates.log"
    # group: "analysis"
    threads: 1
    resources:
        mem_mb=10000
    conda:
        "../environment.yml"
    shell:
        "cgc_interface calculate-effective-rates -n 100000 -d mf_{wildcards.experiment}/{wildcards.run_directory} > {log} 2>&1; sync"

rule evaluate_frap:
    input:
        "mf_{experiment}/{run_directory}/gillespie.finished",
        "mf_{experiment}/{run_directory}/gillespie_timesteps.bin",
        "mf_{experiment}/{run_directory}/gillespie_process.bin",
    output:
        "mf_{experiment}/{run_directory}/evaluations/half_recovery_times.csv"
    log:
        "logs/mf_{experiment}/{run_directory}_evaluate_frap.log"
    # group: "analysis"
    threads: 1
    resources:
        mem_mb=10000
    conda:
        "../environment.yml"
    shell:
        "cgc_interface evaluate-frap -d mf_{wildcards.experiment}/{wildcards.run_directory} -v > {log} 2>&1; sync"

rule temporal_spreads:
    # spread over time (steady-state fluctuations) of the evaluated quantities, used as error bands;
    # the FRAP window needs the half recovery times, hence the dependency on evaluate_frap
    input:
        "mf_{experiment}/{run_directory}/gillespie.finished",
        "mf_{experiment}/{run_directory}/gillespie_timesteps.bin",
        "mf_{experiment}/{run_directory}/gillespie_process.bin",
        "mf_{experiment}/{run_directory}/gillespie_lengths.bin",
        "mf_{experiment}/{run_directory}/gillespie_frap.bin",
        "mf_{experiment}/{run_directory}/gillespie_frap_times.bin",
        "mf_{experiment}/{run_directory}/evaluations/half_recovery_times.csv"
    output:
        "mf_{experiment}/{run_directory}/evaluations/temporal_spreads.json"
    log:
        "logs/mf_{experiment}/{run_directory}_temporal_spreads.log"
    threads: 1
    resources:
        mem_mb=10000
    conda:
        "../environment.yml"
    shell:
        "cgc_interface calculate-temporal-spreads -d mf_{wildcards.experiment}/{wildcards.run_directory} > {log} 2>&1; sync"

rule aggregate_evaluations:
    input:
        "mf_{experiment}/{run_directory}/evaluations/statistics.json",
        "mf_{experiment}/{run_directory}/evaluations/polymer_hist.csv",
        "mf_{experiment}/{run_directory}/evaluations/polymer_bin_edges.csv",
        "mf_{experiment}/{run_directory}/evaluations/length_bin_edges.csv",
        "mf_{experiment}/{run_directory}/evaluations/length_hist.csv",
        "mf_{experiment}/{run_directory}/evaluations/effective_rates.csv",
        "mf_{experiment}/{run_directory}/evaluations/half_recovery_times.csv",
        "mf_{experiment}/{run_directory}/evaluations/temporal_spreads.json"
    output:
        touch("mf_{experiment}/{run_directory}/finished/finished.txt")
    log:
        "logs/mf_{experiment}/{run_directory}_aggregate_evaluations.log"
    # group: "aggregate"
    threads: 1
    resources:
        max_runtime=5, # minutes to move files and create finished.txt
        mem_mb=2000
    shell:
            "mkdir -pv mf_{wildcards.experiment}/{wildcards.run_directory}/finished && sync"

rule finish_experiment:
    input:
        expected_outputs
    output:
        touch("{experiment}/all_finished.txt")
    conda:
        "../environment.yml"
    # group: "aggregate"
    resources:
        max_runtime=5, # aggregation should not take long
        mem_mb=100
    shell:
        "true"