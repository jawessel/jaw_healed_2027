#!/bin/bash
#SBATCH --job-name=aqHIA
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500MB
#SBATCH --time=0:15:00
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log

# this script takes a scenario name as input
# if a second input is given, tries to run reduced vulnerability with shift_vln=$2
# standard shift_vln in main analysis is 5L
# tries to run for both standard and MTFR if available
# bias correction set to TRUE by default in R script

# Load necessary modules
module purge
module load anaconda3/2025.12
conda activate r_dnscl

# Timing
date
start=`date +%s.%N`

echo $1

if [[ -n "$2" ]]; then
    Rscript 3b_healthImpacts_gridded_gemm_reduced_vulnerability.R scenario=$1 shift_vln=$2
else
    Rscript 3_healthImpacts_gridded_gemm.R scenario=$1
fi

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"
