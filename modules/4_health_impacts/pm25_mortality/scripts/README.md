PM2.5-attributable mortality and population-weighted PM2.5 concentrations.

These scripts do not require a compute cluster, but some job scripts are provided.

First, run 1_disease_allocation.R, which produces the baseline mortality (mort_0) files. (This step is already done)

Run 2_wt_pm25_conc.R (using slurm script run_wt_pm25.sh if needed) to get weighted PM2.5 concentrations.

Then, run 3_healthImpacts_gridded_gemm to get gridded PM2.5-attributable mortality (using slurm script run_gridded_health_impacts_gemm.sh if needed).

To run reduced vulnerability scenarios, pass a reduced vulnerability scenario string to healthImpacts_gridded_gemm / run_gridded_health_impacts_gemm.sh. The main analysis uses "5L". Other options for shift_vln: "10", "20", "5L", "10L", "20L" (10yr, 20yr, 5yr linear over time, 10yr linear over time, 20yr linear over time)

If called from command line / slurm, the main function in healthImpacts_gridded_gemm will run both standard and MTFR scenarios.

Note: "mtfr" corresponds to the end-of-pipe control scenario, produced using GAINS MTFR data (see Methods).

Note: bias correction set to TRUE by default.