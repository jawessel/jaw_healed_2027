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

# this script is called from projections_nonba.sh

#export LD_LIBRARY_PATH=<path_to_conda>/envs/r_dnscl/lib:$LD_LIBRARY_PATH # if needed

#MDL=CESM2-WACCM
ssp=SSP2
#ADAPT=NoAdapt
#SCEN=GCAM82_reference

# Timing
date
start=`date +%s.%N`

Rscript AggregateProjections_nonba.R mdl=$3 SSP=$ssp adapt=$2 scen=$1

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"