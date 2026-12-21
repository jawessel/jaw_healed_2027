#!/bin/bash

#SBATCH --job-name=bias-adjust
#SBATCH --time=16:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=84GB
#SBATCH --output=logfiles/bias_adjust_%j.log
#SBATCH --error=logfiles/bias_adjust_%j.log

set -e

module load anaconda3/2025.12
conda activate stitch-ba

# Timing
date
start=`date +%s`

# Run script with start_year, end_year, scenario name, ESM name, and climate variable (tas/tasmin/tasmax, etc.) as arguments. start_year=1980 and end_year=2100 in main analysis.
python 2_bias_adjust.py $1 $2 $3 $4 $5

# End timing and print runtime
date
end=`date +%s`
runtime=$((end-start))
hours=$((runtime / 3600))
minutes=$(( (runtime % 3600) / 60 ))
seconds=$(( (runtime % 3600) % 60 ))
echo "Completed in $hours hours, $minutes minutes, $seconds seconds"

# note: can be run without parallel computing, but takes much longer.
# example command to run this script: sbatch 2_bias_adjust.sh 1980 2100 reference CESM2-WACCM tas