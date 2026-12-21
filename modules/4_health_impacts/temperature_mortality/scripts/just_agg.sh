#!/bin/bash
#SBATCH --job-name=project
#SBATCH --nodes=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log

# Load necessary modules
module purge
module load R/4.4.2
module load anaconda3/2025.12
conda activate stitch-ba

# this script is called from projections.sh, so all inputs are passed from that
# 1st input: scenario
# 2nd input: adaptation level (ClimAdapt for main analysis)
# 3rd input: ESM name (only CESM2-WACCM currently supported)
# 4th input "runstyle" should be set as either "single" or "mc" (mc for monte carlo on 2100 only; "single" is standard for this analysis)

#export LD_LIBRARY_PATH=<path_to_conda>/envs/r_dnscl/lib:$LD_LIBRARY_PATH # if needed

#MDL=CESM2-WACCM
ssp=SSP2
#ADAPT=NoAdapt
#SCEN=reference

# Timing
date
start=`date +%s.%N`

Rscript AggregateProjections.R mdl=$3 SSP=$ssp adapt=$2 scen=$1 runstyle=$4

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"