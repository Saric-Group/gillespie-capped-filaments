ndirs=$(find . -maxdepth 1 -type d -regex ".*/nucleation\_rate\_.*" | wc -l)
echo "ndirs: $ndirs"
sbatch --array=1-$ndirs jobscript.sh