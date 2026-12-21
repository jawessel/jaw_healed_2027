#!/bin/bash
#SBATCH --job-name=project
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=800MB
#SBATCH --time=12:00:00
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log

# this script takes a scenario as input, with an optional second input (integer) for choosing a starting point when running monte carlo
# optional second input is for when the monte carlo does not fully finish in a single job and must be rerun to finish up.

# Load necessary modules
module purge
module load R/4.4.2
module load anaconda3/2025.12
conda activate stitch-ba

#export LD_LIBRARY_PATH=<path_to_conda>/envs/r_dnscl/lib:$LD_LIBRARY_PATH # if needed

MDL=CESM2-WACCM
ssp=SSP2
ADAPT=ClimAdapt
RUNSTYLE=single #set as "single" or "mc" (monte carlo)
#SCEN=reference

# Timing
date
start=`date +%s.%N`

if [[ "$RUNSTYLE" == "single" ]]; then
    if ! [ -f "../outputs/IR_mortrate/${1}_MortRate_${MDL}_${ssp}_${ADAPT}.rds" ]; then
        Rscript RunProjections.R mdl=$MDL SSP=$ssp adapt=$ADAPT scen=$1 runstyle=$RUNSTYLE ncpu=1 x=1
    fi
fi

if [[ "$RUNSTYLE" == "mc" ]]; then
    if ! [ -f "../outputs/2100_montecarlo/${1}_2100MortRate_${MDL}_${ssp}_${ADAPT}.rds" ]; then
        Rscript RunProjections.R mdl=$MDL SSP=$ssp adapt=$ADAPT scen=$1 runstyle=$RUNSTYLE ncpu=$SLURM_CPUS_PER_TASK x=$2
    fi
fi

sbatch just_agg.sh $1 $ADAPT $MDL $RUNSTYLE

# End timing and print runtime
end=`date +%s.$N`
runtime=$( echo "($end - $start) / 60" | bc -l )
date
echo "Run completed in $runtime minutes"

if [[ "$RUNSTYLE" == "single" ]]; then
    if files=(./temp/temp_results_$1_${ADAPT}_${MDL}/*); [[ "${#files[@]}" -ge 24378 ]]; then
        echo "Removing temp files..."
        if [ -f "../outputs/IR_mortrate/${1}_MortRate_${MDL}_${ssp}_${ADAPT}.rds" ]; then
            rm -r temp/temp_results_$1_${ADAPT}_${MDL}
        fi
    fi
fi

if [[ "$RUNSTYLE" == "mc" ]]; then
    if files=(./temp/temp_mc_results_$1_${ADAPT}_${MDL}_${SLURM_ARRAY_TASK_ID}/*); [[ "${#files[@]}" -ge 24378 ]]; then
        echo "Removing temp files..."
        if [ -f "./temp/mc/${1}_2100MortRate_MonteCarlo_${ADAPT}_${SLURM_ARRAY_TASK_ID}.rds" ]; then
            echo "Seriously removing files"
            rm -r temp/temp_mc_results_${1}_${ADAPT}_${MDL}_${SLURM_ARRAY_TASK_ID}/
        fi
    fi
fi