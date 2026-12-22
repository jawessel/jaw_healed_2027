#!/bin/bash
#SBATCH --job-name=project
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=800MB
#SBATCH --time=21:00:00
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log

# this script takes three inputs: scenario name, adaptation setting, and ESM model name

# Load necessary modules
module purge
module load R/4.4.2
module load anaconda3/2025.12
conda activate stitch-ba

#export LD_LIBRARY_PATH=<path_to_conda>/envs/r_dnscl/lib:$LD_LIBRARY_PATH # if needed

MDL=CESM2-WACCM
ssp=SSP2
ADAPT=ClimAdapt
#SCEN=reference

# Timing
date
start=`date +%s.%N`

if ! [ -f "./IR_mortrate/${1}_MortRate_${MDL}_${ssp}_${ADAPT}_nonba.rds" ]; then
    Rscript RunProjections_nonba.R mdl=$MDL SSP=$ssp adapt=$ADAPT scen=$1
fi

sbatch just_agg_nonba.sh $1 $ADAPT $MDL

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"

echo "Removing temp files..."
if files=(./temp/temp_results_nonba_$1_${ADAPT}_${MDL}/*); [[ "${#files[@]}" -ge 24378 ]]; then
    if [ -f "./IR_mortrate/${1}_MortRate_${MDL}_${ssp}_${ADAPT}_nonba.rds" ]; then
        rm -r temp/temp_results_nonba_$1_${ADAPT}_${MDL}
    fi
fi
