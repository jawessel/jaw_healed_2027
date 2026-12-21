#!/bin/bash
#SBATCH --job-name=dnscl
#SBATCH --nodes=1
#SBATCH --mem=128G #128G for full run with aircraft
#SBATCH --time=01:20:00
#SBATCH --output=logfiles/%A.%a.log
#SBATCH --error=logfiles/%A.%a.log

# Load necessary modules
module purge
module load anaconda3/2025.12

# activate conda env for downscaling in R
conda activate r_dnscl

#export LD_LIBRARY_PATH=<path_to_conda>/envs/r_dnscl/lib:$LD_LIBRARY_PATH # if needed

# when calling this script, provide a scenario
SCENARIO=$1

# if aggregation hasn't already been done
#cd ../GCAM_to_IAMC_Aggregation
#Rscript GCAM_to_IAMC_emissions_aggregation.R scenario=$SCENARIO
#cd ../emissions_downscaling

# main script call
Rscript --no-save --no-restore exe/launchpad/launch_downscaling_gridding.R GCAM82 Harmonized-DB ../../0_GCAM_to_IAMC_Aggregation/output_mtfr/GCAM_output_${SCENARIO}.xlsx ../../../../intermediate_model_outputs/3_air_quality/emissions_downscaling/module-B/${SCENARIO}_mtfr/ ../../../../intermediate_model_outputs/3_air_quality/emissions_downscaling/module-C/${SCENARIO}_mtfr/ gridding

# activate different conda env for python scripts (same one used for stitches, etc.)
conda deactivate
conda activate stitch-ba

# format outputs into InMAP COARDSFiles
python format_em_dnscl_to_inmap_mtfr.py $SCENARIO

# generate InMAP config files for each year by editing a default template file
python generate_inmap_toml_mtfr.py $SCENARIO