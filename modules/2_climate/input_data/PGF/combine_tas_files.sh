#!/bin/bash

#SBATCH --job-name=tas
#SBATCH --time=7:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2GB
#SBATCH --output=tas_%j.log
#SBATCH --error=tas_%j.log


module load anaconda3/2025.12
conda activate stitch-ba


python combine_tas_files.py

