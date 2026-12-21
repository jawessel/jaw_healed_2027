#!/bin/bash
#SBATCH --job-name=InMAP196          # Job name
#SBATCH --nodes=1                    # Number of nodes
#SBATCH --ntasks=1                   # Number of tasks
#SBATCH --cpus-per-task=1            # Number of CPU cores per task
#SBATCH --mem=60G                    # Memory per node
#SBATCH --time=12:00:00              # Time limit (HH:MM:SS)
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log
#SBATCH --array=0-16


date
start=`date +%s`

SCENARIO=$1
YEAR=$((2020 + 5*SLURM_ARRAY_TASK_ID)) # years are 2020-2100 every five years

echo $SCENARIO $YEAR

mkdir ../../../intermediate_model_outputs/3_air_quality/global_InMAP/${SCENARIO}_mtfr

cd inmap-1.9.6/

./inmap run steady --NumIterations 5000 --config=/scratch/gpfs/WEIPENG/Jacob_Wessel/InMAP/config_files/${SCENARIO}_mtfr/${SCENARIO}_${YEAR}_config.toml

date
end=`date +%s`
runtime=$((end-start))
hours=$((runtime / 3600))
minutes=$(( (runtime % 3600) / 60 ))
seconds=$(( (runtime % 3600) % 60 ))
echo "job completed in $hours hours, $minutes minutes, $seconds seconds"