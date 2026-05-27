module load miniconda
conda activate capped_filaments
snakemake --profile snake_profiles.yml \
    -s snakefile.smk \
    --rerun-incomplete \
    --config experiment_directory=mf_test_snakemake