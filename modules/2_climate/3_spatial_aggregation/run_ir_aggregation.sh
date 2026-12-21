#!/bin/bash

#SBATCH --job-name=ir_agg
#SBATCH --time=2:00:00
#SBATCH --mem=32GB
### takes 24GB when CESM2-WACCM is used
#SBATCH --output=logfiles/%A_%a.log
#SBATCH --error=logfiles/%A_%a.log

# this script must be called with three inputs: a scenario name, ESM name (only CESM2-WACCM supported currently), and variable (e.g., 'tas')
# example: sbatch run_ir_aggregation.sh reference CESM2-WACCM tas

# bias correction is turned on by default (see below)

module load anaconda3/2025.12
conda activate stitch-ba

# Timing
date
start=`date +%s`

bias_adj=bapgf_dens_wt #set to nonba for non-bias-corrected

# Run script
python 2_ir_aggregation.py $1 $2 $3 $bias_adj

# End timing and print runtime
date
end=`date +%s`
runtime=$((end-start))
hours=$((runtime / 3600))
minutes=$(( (runtime % 3600) / 60 ))
seconds=$(( (runtime % 3600) % 60 ))
echo "Completed in $hours hours, $minutes minutes, $seconds seconds"
