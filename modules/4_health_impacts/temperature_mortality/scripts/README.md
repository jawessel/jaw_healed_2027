Temperature-attributable mortality

These scripts do not require a compute cluster to run, but will take substantially longer on a desktop.
The exception is the calc\_MMT scripts, which are fast and light.

Job scripts are provided for cluster runs.

First, run calc\_mmt.sh to generate the minimum mortality temperatures by impact region and age group for each scenario.
This script runs quickly, so the R script can also be run directly without using a compute cluster.

Then, use projections\_single\_allyears.sh to run the main projections for each scenario (calls RunProjections.R and then AggregateProjections.R)
The other script, projections\_mc\_2100.sh, runs the Monte Carlo for the year 2100 to get the uncertainty interval around the temperature-attributable mortality.

This code is adapted from:
Harding, A., Vecchi, G. A., Yang, W. \& Keith, D. W. Impact of solar geoengineering on temperature-attributable mortality. Proceedings of the National Academy of Sciences 121, e2401801121 (2024).



Outputs are split into two zip files to limit file size. When uncompressing, they should be recombined into a single IR\_mortrate folder.

