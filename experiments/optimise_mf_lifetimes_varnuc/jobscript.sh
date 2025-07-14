#!/bin/bash
#SBATCH --job-name=OptMF
#SBATCH --output=logs/%A_%a_optimisation_log.txt
#        %A and %a are placeholders for the jobid and taskid, resp.
#
#Number of CPU cores to use within one node
#SBATCH -c 1
#
#Define the number of hours the job should run. 
#Maximum runtime is limited to 10 days, ie. 240 hours
#SBATCH --time=60:00:00
#
#Define the amount of RAM used by your job in GigaBytes
#In shared memory applications this is shared among multiple CPUs
#SBATCH --mem=2G
#
#Do not requeue the job in the case it fails.
#SBATCH --no-requeue
#
#Do not export the local environment to the compute nodes
#SBATCH --export=NONE
unset SLURM_EXPORT_ENV
module load conda
conda activate capped_filaments

dirlist=$(find . -maxdepth 1 -type d -regex ".*/nucleation\_rate\_.*" | sort)
selected_dir=$(echo "$dirlist" | sed -n "${SLURM_ARRAY_TASK_ID}p")
echo "Selected directory: $selected_dir"

cd $selected_dir

srun python -u ../run_optimisation.py > optimisation_log.txt 2>&1