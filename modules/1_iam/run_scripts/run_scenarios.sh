#!/bin/bash
#SBATCH --job-name=gcam8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=14G
#SBATCH --time=24:00:00
#SBATCH --output=logfiles/%A.%a.out
#SBATCH --error=logfiles/%A.%a.err
#SBATCH --array=1-9

# Load necessary modules
module purge
module load gcc-toolset/14
module load java/11

# Set environment variables
export GCAM_HOME=/home/GCAM82/gcam-core
export EIGEN_INCLUDE=$GCAM_HOME/libs/eigen
export BOOST_LIB=$GCAM_HOME/libs/boost-lib/stage/lib
export LD_LIBRARY_PATH=$BOOST_LIB:$LD_LIBRARY_PATH

# Navigate to the executable directory
cd $GCAM_HOME/exe

# (for array jobs) specify filenames of config files in an array, and choose one based on the SLURM task ID
FILES=(./config_files/config_ghg_constr_incLUC_os*)
FILE=${FILES[$SLURM_ARRAY_TASK_ID-1]}

# to run a single scenario, provide the config file path here and comment out the #SBATCH --array line up top.
#FILE=./config_files/reference.xml

# strip file path to get scenario name
configfile=$(basename "$FILE")
file=${configfile:7}
scen=${file%.*}

date
echo $scen
start=`date +%s`

# Run GCAM with the specified configuration file
./gcam.exe -C$FILE

date
end=`date +%s`
runtime=$((end-start))
hours=$((runtime / 3600))
minutes=$(( (runtime % 3600) / 60 ))
seconds=$(( (runtime % 3600) % 60 ))
echo "GCAM run completed in $hours hours, $minutes minutes, $seconds seconds"

### diagnostic queries ###
# note: loading R below assumes all required packages are installed in order to run query scripts (notably, rgcam and dplyr)
module purge
module load R/4.4.2

# replace path as needed to get to rscripts directory
cd /home/modules/1_iam/query_scripts/rscripts
Rscript temperature_quer.R $scen
Rscript emissions_quer.R $scen
Rscript diagnostic_quer.R $scen