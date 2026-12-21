import pyproj

import os
import importlib
import socket
import sys
import warnings

#from pathlib import Path
#ext_site_pkg = Path("./package_files/").resolve()
#if str(ext_site_pkg) not in sys.path:
#    sys.path.append(str(ext_site_pkg))

import basd
import dask
from dask.distributed import Client, LocalCluster
import numpy as np
import pandas as pd
import plotly.express as px
import xarray as xr

proj_data_dir = os.path.join(sys.prefix, 'share', 'proj')
if os.path.exists(proj_data_dir):
    pyproj.datadir.set_data_dir(proj_data_dir)
else:
    warnings.warn(f"PROJ data directory not found at {proj_data_dir}. Relying on pyproj to find it.")

# code adapted from https://github.com/JGCRI/basd/blob/main/notebooks/quickstarter.ipynb

if __name__ == "__main__":
    output_dir = os.path.join('../../../intermediate_model_outputs/2_climate/tas_output_data/2_bias_corrected',sys.argv[3])
    os.makedirs(output_dir, exist_ok = True)
    ba_day_output_file = f'{sys.argv[5]}_sim_fut_bapgf_day_coarse_{sys.argv[4]}_{sys.argv[3]}_{str(sys.argv[1])}-{str(sys.argv[2])}.nc'
    ba_mon_output_file = f'{sys.argv[5]}_sim_fut_bapgf_mon_coarse_{sys.argv[4]}_{sys.argv[3]}_{str(sys.argv[1])}-{str(sys.argv[2])}.nc'
    
    # set inputs to match the climate_integration_metarepo syntax in borrowed functions
    input_sim_data_path = '../../../intermediate_model_outputs/2_climate/tas_output_data/1_stitched'
    input_ref_data_path = '../input_data/PGF'
    time_chunk = 100
    run_object = pd.DataFrame({'ESM':sys.argv[4],
                               'Variable':sys.argv[5],
                               'Scenario':sys.argv[3],
                               'application_period':f'{str(sys.argv[1])}-{str(sys.argv[2])}',
                               'target_period':'1948-2016',
                               'lat_chunk_size':30,
                               'lon_chunk_size':30},
                               index=['params']).iloc[0]
    print(run_object, flush=True)
    
    # NetCDF output encoding
    # Ensure the fill value has the same data type as the variable (float32 for 'tas').
    # Using a native Python float (64-bit) can cause issues with some backends.
    fill_value_tas = np.float32(1e+20)
    coarse_encoding = {'missing_value': fill_value_tas, '_FillValue': fill_value_tas}

    print('Ready to run', flush=True)
    
    # Configure Dask cluster based on SLURM environment
    slurm_cpus = os.environ.get('SLURM_CPUS_PER_TASK')
    n_workers = int(slurm_cpus) if slurm_cpus else 4

    # Create unique temp path to avoid conflicts in parallel jobs
    job_id = os.environ.get('SLURM_JOB_ID', 'local')
    task_id = os.environ.get('SLURM_ARRAY_TASK_ID', '')
    unique_id = f"{job_id}_{task_id}" if task_id else job_id
    temp_path = os.path.join('./temp', unique_id)
    os.makedirs(temp_path, exist_ok=True)

    print(f"SLURM CPUs per task: {slurm_cpus}. Starting Dask cluster with {n_workers} workers.", flush=True)
    print(f"unique temp path: {temp_path}", flush=True)

    with LocalCluster(processes=True, n_workers=n_workers, threads_per_worker=1, name=f'cluster{unique_id}') as cluster, Client(cluster) as client:
        print(f"Dask dashboard available at: {client.dashboard_link}", flush=True)
            
        # tas
        params = basd.Parameters(trend_preservation='additive',
                                 distribution='normal',
                                 if_all_invalid_use=0, n_iterations=10)
        # pr
        # params = basd.Parameters(lower_bound=0, lower_threshold=0.0000011574,
        #                          trend_preservation='mixed',
        #                          distribution='gamma',
        #                          if_all_invalid_use=0, n_iterations=20)        

        # --- 1. Data Loading and Initialization ---
        print("Preparing data and initializing bias adjustment...", flush=True)

        # File name patterns
        sim_data_pattern = f'stitched_{run_object.ESM}_{run_object.Variable}_{run_object.Scenario}.nc'
        obs_reference_data_pattern = f'{run_object.Variable}_*.nc'
        
        # Get application and target periods
        app_start, app_end = run_object.application_period.split('-')
        ref_start, ref_end = run_object.target_period.split('-')
        
        # Use a `with` block to ensure source files are properly managed.
        # The files will remain open for the duration of the `init_bias_adjustment`
        # call, allowing Dask to lazily read data as needed.
        with xr.open_mfdataset(os.path.join(input_sim_data_path, sim_data_pattern), chunks={'time': time_chunk}) as sim_data, \
             xr.open_mfdataset(os.path.join(input_ref_data_path, obs_reference_data_pattern), chunks={'time': time_chunk}) as obs_data:
        
            def clean_dataset(ds, variable_name):
                """Selects the data variable, keeping all its coordinates."""
                return ds[[variable_name]]
        
            # Lazily subset and clean the data. No data is loaded into memory here.
            sim_app_lazy = clean_dataset(sim_data.sel(time=slice(app_start, app_end)), run_object.Variable)
            sim_ref_lazy = clean_dataset(sim_data.sel(time=slice(ref_start, ref_end)), run_object.Variable)
            obs_ref_lazy = clean_dataset(obs_data.sel(time=slice(ref_start, ref_end)), run_object.Variable)
            
            # Remove leap days (still lazy)
            obs_reference_data = obs_ref_lazy.sel(time=~((obs_ref_lazy.time.dt.month == 2) & (obs_ref_lazy.time.dt.day == 29)))
            sim_reference_data = sim_ref_lazy.sel(time=~((sim_ref_lazy.time.dt.month == 2) & (sim_ref_lazy.time.dt.day == 29)))
            sim_application_data = sim_app_lazy.sel(time=~((sim_app_lazy.time.dt.month == 2) & (sim_app_lazy.time.dt.day == 29)))
            
            # Initializing Bias Adjustment https://jgcri.github.io/basd/reference/api.html#initialize-bias-adjustment
            # This function will trigger Dask to read from the source files and write to intermediate Zarr stores.
            ba = basd.init_bias_adjustment(
                obs_reference_data, sim_reference_data, sim_application_data,
                run_object.Variable, params, run_object.lat_chunk_size, run_object.lon_chunk_size,
                temp_path = temp_path
            )

        print("Initialization complete. Source files closed.", flush=True)

        # Perform adjustment and save at daily resolution https://jgcri.github.io/basd/reference/api.html#perform-bias-adjustment
        # This function reads from the intermediate Zarr stores created during initialization.
        basd.adjust_bias(
            init_output = ba, output_dir = output_dir,
            day_file = ba_day_output_file, month_file = ba_mon_output_file,
            clear_temp = True, encoding={run_object.Variable: coarse_encoding}
        )

        client.close()
        cluster.close()
