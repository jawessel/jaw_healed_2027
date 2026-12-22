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
# bias correction set to TRUE by default in R script

# Load necessary modules
module purge
module load anaconda3/2025.12
conda activate r_dnscl

# Timing
date
start=`date +%s.%N`

echo $1

Rscript healthImpacts_gridded.R scenario=$1

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"

# run this with, e.g.:
#sbatch run_gridded_health_impacts.sh reference
#sbatch run_gridded_health_impacts.sh ghg_constr_incLUC
#sbatch run_gridded_health_impacts.sh ghg_constr_incLUC_limCCS_strict
#sbatch run_gridded_health_impacts.sh ghg_constr_incLUC_os0
#sbatch run_gridded_health_impacts.sh ghg_constr_incLUC_os1
#sbatch run_gridded_health_impacts.sh ghg_constr_incLUC_os2
#sbatch run_gridded_health_impacts.sh ghg_constr_incLUC_os3