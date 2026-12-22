#!/bin/bash
#SBATCH --job-name=mmt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=1500MB
#SBATCH --time=00:02:00
#SBATCH --output=logfiles/%A.%a.out
#SBATCH --error=logfiles/%A.%a.err

# Load necessary modules
module purge
module load R/4.4.2
module load anaconda3/2025.12
conda activate stitch-ba

# this script must be called with a scenario name as input.

#export LD_LIBRARY_PATH=<path_to_conda>/envs/r_dnscl/lib:$LD_LIBRARY_PATH # if needed

MDL=CESM2-WACCM
ssp=SSP2
#SCEN=reference

# Timing
date
start=`date +%s.%N`

#Rscript MMT_calc_nonba.R mdl=$2 SSP=$ssp scen=$SCEN
Rscript MMT_calc_nonba.R mdl=$MDL SSP=$ssp scen=$1

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"

### usage example: sbatch calc_MMT_nonba.sh ghg_constr_incLUC_limCCS_strict