#!/bin/bash

#SBATCH --job-name=bgrid_ir
#SBATCH --time=8:00:00
#SBATCH --mem=24GB
### takes 24GB when CESM2-WACCM is used
#SBATCH --output=logfiles/%A_%a.log
#SBATCH --error=logfiles/%A_%a.log
#SBATCH --array=0-220

# this script must be called with three inputs: a scenario name, ESM name (only CESM2-WACCM supported currently), and variable (e.g., 'tas')
# example: sbatch run_grid_to_impact_region.sh reference CESM2-WACCM tas

# bias correction is turned on by default (see below)

module load anaconda3/2025.12
conda activate stitch-ba

# time required for each array job is around 2.5-4 hours per scenario, but can go higher
# for 1980-2100, 221 jobs needed: len(times) = 44165
# note that SBATCH --array flag should be 0-indexed based on how I wrote the code in batch_ba_grid_to_ir.py

# Timing
date
start=`date +%s`

bias_adj=bapgf_dens_wt #set to nonba for non-bias-corrected

# Run script
python 1_grid_to_impact_region.py $1 $2 $3 $bias_adj $SLURM_ARRAY_TASK_ID

# End timing and print runtime
date
end=`date +%s`
runtime=$((end-start))
hours=$((runtime / 3600))
minutes=$(( (runtime % 3600) / 60 ))
seconds=$(( (runtime % 3600) % 60 ))
echo "Completed in $hours hours, $minutes minutes, $seconds seconds"
