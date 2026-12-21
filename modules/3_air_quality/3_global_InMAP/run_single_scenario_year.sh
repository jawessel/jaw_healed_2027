#!/bin/bash
#SBATCH --job-name=InMAP196          # Job name
#SBATCH --nodes=1                    # Number of nodes
#SBATCH --ntasks=1                   # Number of tasks
#SBATCH --cpus-per-task=1            # Number of CPU cores per task
#SBATCH --mem=60G                    # Memory per node
#SBATCH --time=13:00:00              # Time limit (HH:MM:SS)
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log


date
start=`date +%s`

SCENARIO=$1
YEAR=$2

echo $SCENARIO $YEAR

cd inmap-1.9.6/

./inmap run steady --NumIterations 5000 --config=../config_files/${SCENARIO}/${SCENARIO}_${YEAR}_config.toml

date
end=`date +%s`
runtime=$((end-start))
hours=$((runtime / 3600))
minutes=$(( (runtime % 3600) / 60 ))
seconds=$(( (runtime % 3600) % 60 ))
echo "job completed in $hours hours, $minutes minutes, $seconds seconds"