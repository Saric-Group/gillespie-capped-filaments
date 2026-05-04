ndirs=$(find . -maxdepth 1 -type d -regex ".*/pmfrac\_.*" | wc -l)
echo "ndirs: $ndirs"
sbatch --array=1-$ndirs slurm_run.sh