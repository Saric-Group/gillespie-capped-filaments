dirlist=$(find . -type d -regex ".*nc_.*" | sort)

if [ -z "$SLURM_ARRAY_TASK_COUNT" ]; then
    echo "SLURM_ARRAY_TASK_COUNT is not defined. Using a single job."
    num_array_jobs=1
    array_id=0
else
    echo "Found array job. Task ID: $SLURM_ARRAY_TASK_ID"
    num_array_jobs=$SLURM_ARRAY_TASK_COUNT
    array_id=$SLURM_ARRAY_TASK_ID
fi

dirlist=$(echo "$dirlist" | awk "NR % $num_array_jobs == $array_id")

for dir in $dirlist
do
    echo "Running simulation in $dir"
    cd $dir
    srun ../../../build/cgcfilaments -in cgc_input.json
    cd ../
done