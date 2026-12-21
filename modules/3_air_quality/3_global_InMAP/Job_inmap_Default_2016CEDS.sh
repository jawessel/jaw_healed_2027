#!/bin/bash
#SBATCH --job-name=inmap_2016CEDS      # Job name
#SBATCH --nodes=1                    # Number of nodes
#SBATCH --ntasks=1                   # Number of tasks
#SBATCH --cpus-per-task=1            # Number of CPU cores per task
#SBATCH --mem=48G                    # Memory per node
#SBATCH --time=24:00:00              # Time limit (HH:MM:SS)
#SBATCH --output=Job_inmap_Default_2016CEDS.log     # Standard output log
#SBATCH --error=Job_inmap_Default_2016CEDS.log       # Standard error log

cd inmap-1.9.6/

./inmap run steady --NumIterations 5000 --config=../config_files/default_2016CEDS.toml
