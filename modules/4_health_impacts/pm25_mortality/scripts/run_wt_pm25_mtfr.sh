#!/bin/bash
#SBATCH --job-name=wt_pm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500MB
#SBATCH --time=1:00:00
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log

# Load necessary modules
module purge
module load anaconda3/2025.12
conda activate r_dnscl

# Timing
date
start=`date +%s.%N`

Rscript 2b_wt_pm25_conc_mtfr.R

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"