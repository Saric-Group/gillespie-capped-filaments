module load miniconda
conda activate capped_filaments
snakemake --profile snake_profiles.yml \
    -s snakefile.smk \
    --config experiment_directory=mf_test_snakemake \
    --jobs unlimited \
    --printshellcmds \
    --rerun-incomplete \
    --slurm-array-limit 50 \
    --slurm-array-jobs 'run_single_multifilament, statistics, distributions, effective_rates, evaluate_frap'