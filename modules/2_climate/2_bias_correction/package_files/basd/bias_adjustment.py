import datetime as dt
import os
import shutil

import dask
from dask.distributed import progress, get_client
import dask.array as da
import zarr
import numpy as np
import xarray as xr
import warnings

from basd.ba_params import Parameters
import basd.regridding as rg
import basd.utils as util
import basd.one_loc_output as olo


def running_window_mode(result, window_centers, data_loc, days, years, long_term_mean, params):
    """
    Performs bias adjustment in running window mode

    Parameters
    ----------
    result: xr.DataArray
        Copy of the data to be adjusted (in 1D xarray)
    window_centers: np.Array
        List of days to center window around
    data_loc: dict
        the three data arrays that we need in the specified location
    days: dict
        array of days for each input data array
    years: dict
        array of years for each input data array
    long_term_mean: dict
        array of means for each input data array
    params: Parameters
        object that holds parameters for bias adjustment

    Returns
    -------
    result: xr.DataArray
        1D array containing time series of adjusted values
    unadjusted_number: int
        Number of windows which were left unadjusted
    non_standard_number: int
        Number of windows which were adjusted using a non-default method
    """
    # Diagnostic values
    unadjusted_number = 0
    non_standard_number = 0

    # Adjust bias for each window center
    for window_center in window_centers:
        data_this_window, years_this_window = util.get_data_in_window(window_center, data_loc,
                                                                      days, years, long_term_mean, params)

        # Send data to adjust bias one month
        result_this_window, unadjusted, non_standard = util.adjust_bias_one_month(data_this_window, years_this_window,
                                                        params)

        # Update diagnostic value
        unadjusted_number += unadjusted
        non_standard_number += non_standard

        # put central part of bias-adjusted data into result
        m_ba = util.window_indices_for_running_bias_adjustment(days['sim_fut'], window_center, 31, years=years['sim_fut'])
        m_keep = util.window_indices_for_running_bias_adjustment(days['sim_fut'], window_center,
                                                                 params.step_size, years['sim_fut'])
        m_ba_keep = np.in1d(m_ba, m_keep)
        result[m_keep] = result_this_window[m_ba_keep]

    return result, unadjusted_number, non_standard_number


def month_to_month_mode(result, data_loc, month_numbers, years, long_term_mean, params):
    """
    Performs bias adjustment in month-to-month mode

    Parameters
    ----------
    result: xr.DataArray
        Copy of the data to be adjusted (in 1D xarray)
    data_loc: dict
        the three data arrays that we need in the specified location
    month_numbers: dict
        array of months for each input data array
    years: dict
        array of years for each input data array
    long_term_mean: dict
        array of means for each input data array
    params: Parameters
        object that holds parameters for bias adjustment

    Returns
    -------
    result: xr.DataArray
        1D array containing time series of adjusted values
    unadjusted_number: int
        Number of months which were left unadjusted
    non_standard_number: int
        Number of months which were adjusted using a non-default method
    """
    # Diagnostic values
    unadjusted_number = 0
    non_standard_number = 0

    # Adjust bias for each window center
    for month in params.months:
        data_this_month, years_this_month = util.get_data_in_month(month, data_loc,
                                                                   years, month_numbers,
                                                                   long_term_mean, params)

        # Send data to adjust bias one month
        result_this_month, unadjusted, non_standard = util.adjust_bias_one_month(data_this_month, years_this_month, params)

        # put bias-adjusted data into result
        m = month_numbers['sim_fut'] == month
        result[m] = result_this_month

        # Update diagnostic value
        unadjusted_number += unadjusted
        non_standard_number += non_standard

    return result, unadjusted_number, non_standard_number


def _one_loc_wrapper_for_ufunc(obs_hist_loc, sim_hist_loc, sim_fut_loc, **kwargs):
    """
    Internal wrapper to call the single-location function with kwargs from apply_ufunc.
    This allows passing non-chunked parameters like `days`, `params`, etc.
    """
    return adjust_bias_one_location_parallel(
        obs_hist_loc, sim_hist_loc, sim_fut_loc,
        kwargs['params'],
        kwargs['days'],
        kwargs['month_numbers'],
        kwargs['years']
    )


def adjust_bias_one_location_parallel(obs_hist_loc, sim_hist_loc, sim_fut_loc,
                                      params,
                                      days, month_numbers, years):
    """
    Bias adjusts one grid cell.

    Parameters
    ----------
    obs_hist_loc: np.array
        Historical reference data at given location
    sim_hist_loc: xr.DataArray
        Historical simulated data at given location
    sim_fut_loc: xr.DataArray
        Simulated data at given location over the application period
    params: Parameters
        Object that defines BA parameters
    days: dict
        Arrays of day of month for each data input
    month_numbers: dict
        Arrays of month number for each data input
    years: dict
        Arrays of year for each data input

    Returns
    -------
    sim_fut_ba_loc: xarray.DataArray
        adjusted time series with times, lat and lon
    unadjusted_number: int
        Works as a bool (0 or 1), whether data was adjusted (0) or not (1)
    non_standard_number: int
        Works as a bool (0 or 1), whether data was adjusted using default method (0) or not (1)
    """

    # Put in dictionary for easy iteration
    data_loc = {
        'obs_hist': obs_hist_loc,
        'sim_hist': sim_hist_loc,
        'sim_fut': sim_fut_loc
    }

    # If scaling using climatology, get upper bound for scaling
    ubc_ba = None
    if params.halfwin_ubc:
        ubcs = {
            'obs_hist': util.get_upper_bound_climatology(obs_hist_loc,
                                                         days['obs_hist'],
                                                         params.halfwin_ubc),
            'sim_hist': util.get_upper_bound_climatology(sim_hist_loc,
                                                         days['sim_hist'],
                                                         params.halfwin_ubc),
            'sim_fut': util.get_upper_bound_climatology(sim_fut_loc,
                                                        days['sim_fut'],
                                                        params.halfwin_ubc)
        }
        for key, value in data_loc.items():
            data_loc[key] = util.scale_by_upper_bound_climatology(value, ubcs[key], divide=True)

        ubc_ba = util.ccs_transfer_sim2obs_upper_bound_climatology(ubcs, days)

    # Get long term mean over each time series using valid values
    long_term_mean = {
        'obs_hist': util.average_valid_values(obs_hist_loc, np.nan,
                                              params.lower_bound, params.lower_threshold,
                                              params.upper_bound, params.upper_threshold),
        'sim_hist': util.average_valid_values(sim_hist_loc, np.nan,
                                              params.lower_bound, params.lower_threshold,
                                              params.upper_bound, params.upper_threshold),
        'sim_fut': util.average_valid_values(sim_fut_loc, np.nan,
                                             params.lower_bound, params.lower_threshold,
                                             params.upper_bound, params.upper_threshold)
    }

    # Result, to be updated as adjustment is made
    result = sim_fut_loc.copy()

    # Get window centers for running window mode
    if params.step_size:
        window_centers = util.window_centers_for_running_bias_adjustment(days, params.step_size)
        result, unadjusted_number, non_standard_number = running_window_mode(result, window_centers, data_loc, days, years, long_term_mean, params)
    else:
        result, unadjusted_number, non_standard_number = month_to_month_mode(result, data_loc, month_numbers, years, long_term_mean, params)

    # If we scaled variable before, time to scale back
    if params.halfwin_ubc:
        result = util.scale_by_upper_bound_climatology(result, ubc_ba, divide=False)

    # Return just resulting array if extra details not requested
    return result, unadjusted_number, non_standard_number


def init_bias_adjustment(obs_hist: xr.Dataset,
                         sim_hist: xr.Dataset,
                         sim_fut: xr.Dataset,
                         variable: str,
                         params: Parameters,
                         lat_chunk_size: int = 5,
                         lon_chunk_size: int = 5,
                         temp_path: str = 'basd_temp_path',
                         periodic: bool = True):
    """
    Prepares data for bias adjustment process. Reshapes data to be conforming with one-another, asserts that
    data is suited for bias adjustment, saves details important to be passed along to bias adjustment process,
    and saves reshaped data to a temp directory with the correct chunks and format to be read in later.

    Parameters
    ----------
    obs_hist: xr.Dataset
        Historical observation data grid
    sim_hist: xr.Dataset
        Historical simulation data grid
    sim_fut: xr.Dataset
        Future simulation data grid
    variable: str
        Name of the variable of interest
    params: Parameters
        Object that specifies the parameters for the variable's SD routine
    lat_chunk_size: int
        Size of Dask chunks in latitude dimension to perform bias adjustment.
        If getting errors or warnings for memory, go for smaller chunks. 5x5 is an already pretty small default.
    lon_chunk_size: int
        Size of Dask chunks in longitude dimension to perform bias adjustment
    temp_path: str
        path to directory where intermediate files are stored
    periodic: bool
        Whether grid wraps around globe longitudinally. Used during regridding interpolation.

    Returns
    -------
    init_output: dict
        Dictionary of details that need to be passed along into the bias adjustment process
    """
    # --- Re-ordered Pre-processing Steps ---

    # 1. Set up initial datasets and save original calendar for later
    input_calendar = sim_hist.time.dt.calendar
    datasets = {
        'obs_hist': obs_hist,
        'sim_hist': sim_hist,
        'sim_fut': sim_fut
    }

    # 2. First, ensure all datasets have standard dimension names
    datasets = util.set_dim_names(datasets)
    obs_hist, sim_hist, sim_fut = datasets['obs_hist'], datasets['sim_hist'], datasets['sim_fut']

    # 3. Trim to full years and find the common historical time period.
    # This is critical to do BEFORE regridding or calendar conversion to ensure
    # the time axes are aligned from the start.
    obs_hist, sim_hist, sim_fut = assert_full_period_coverage(datasets)
    datasets.update({'obs_hist': obs_hist, 'sim_hist': sim_hist, 'sim_fut': sim_fut})

    # 4. Regrid the historical observations to the simulation grid.
    # This is now done on time-aligned data.
    obs_hist = rg.project_onto(obs_hist, sim_hist, variable, periodic)
    datasets['obs_hist'] = obs_hist

    # 5. Convert all datasets to a consistent 'noleap' calendar for processing.
    # This avoids issues with leap days during the windowing operations.
    for key in datasets:
        datasets[key] = datasets[key].convert_calendar('noleap', use_cftime=True)
    obs_hist, sim_hist, sim_fut = datasets['obs_hist'], datasets['sim_hist'], datasets['sim_fut']

    # 6. Final check for spatial consistency after all transformations.
    obs_hist, sim_hist, sim_fut, datasets = assert_consistency_of_data_resolution(datasets)

    # Get time information
    days, month_numbers, years = util.time_scraping(datasets)

    # Save intermediate arrays, but only if they don't already exist to allow for job resumption.
    zarr_paths = {
        'obs_hist': os.path.join(temp_path, 'obs_hist_init.zarr'),
        'sim_hist': os.path.join(temp_path, 'sim_hist_init.zarr'),
        'sim_fut': os.path.join(temp_path, 'sim_fut_init.zarr')
    }

    # Persist the fully transformed datasets into the cluster's memory before writing.
    # This computes the complex graph from all previous steps and simplifies the subsequent
    # write graph, which can prevent corruption issues with to_zarr.
    print("Persisting fully prepared data in cluster memory before writing to Zarr...", flush=True)
    # We chunk here to define the storage chunks on disk, then persist.
    obs_hist = obs_hist.chunk(dict(lon=lon_chunk_size, lat=lat_chunk_size, time=-1))
    sim_hist = sim_hist.chunk(dict(lon=lon_chunk_size, lat=lat_chunk_size, time=-1))
    sim_fut = sim_fut.chunk(dict(lon=lon_chunk_size, lat=lat_chunk_size, time=-1))
    obs_hist, sim_hist, sim_fut = dask.persist(obs_hist, sim_hist, sim_fut)
    # Update the datasets dictionary with the persisted objects
    datasets.update({'obs_hist': obs_hist, 'sim_hist': sim_hist, 'sim_fut': sim_fut})

    for name, ds in datasets.items():
        zarr_path = zarr_paths[name]
        if not os.path.exists(zarr_path):
            print(f"Writing intermediate data to {zarr_path}", flush=True)
            # Now that ds is persisted, the write is a simple memory-to-disk operation.
            # We use compute=True (the default) because it's fast.
            ds.to_zarr(zarr_path, mode='w')
        else:
            print(f"Found existing intermediate data at {zarr_path}, skipping write.", flush=True)

    # Explicitly delete the persisted datasets to help with memory management.
    # The data has been written to Zarr, so it's no longer needed in memory.
    # The .close() calls are for file handles, which are already managed by the
    # 'with' block in the calling script. They are not needed here.
    del obs_hist, sim_hist, sim_fut, datasets

    # Return info that needs to be tracked
    return {
        'temp_path': temp_path,
        'variable': variable,
        'params': params,
        'input_calendar': input_calendar, 
        'days': days, 
        'month_numbers': month_numbers, 
        'years': years,
        'lat_chunk_size': lat_chunk_size,
        'lon_chunk_size': lon_chunk_size
        }


def assert_full_period_coverage(datasets):
    """
    Trims data to full years and ensures historical/reference data cover the same time period.

    Parameters
    ----------
    datasets: dict
        Dictionary with keys being the name of each input dataset, and values being the input datasets.
        This function modifies the datasets in-place.

    Returns
    -------
        obs_hist: xr.Dataset
            The input dataset (obs_hist), trimmed to cover only full, overlapping years.
        sim_hist: xr.Dataset
            The input dataset (sim_hist), trimmed to cover only full, overlapping years.
        sim_fut: xr.Dataset
            The input dataset (sim_fut), trimmed to only contain complete years.
    """
    # Trim each dataset to its own full years (Jan 1 to Dec 31)
    for key, data in datasets.items():
        # Find the first year that starts on Jan 1
        year_starts = data.time.groupby('time.year').min()
        first_valid_year_da = year_starts.where((year_starts.dt.month == 1) & (year_starts.dt.day == 1), drop=True)
        if first_valid_year_da.size == 0:
            raise ValueError(f"Dataset '{key}' does not contain any full years starting on Jan 1.")
        first_valid_year = first_valid_year_da.dt.year.min().item()

        # Find the last year that ends on Dec 31
        year_ends = data.time.groupby('time.year').max()
        last_valid_year_da = year_ends.where((year_ends.dt.month == 12) & (year_ends.dt.day == 31), drop=True)
        if last_valid_year_da.size == 0:
            raise ValueError(f"Dataset '{key}' does not contain any full years ending on Dec 31.")
        last_valid_year = last_valid_year_da.dt.year.max().item()

        datasets[key] = data.sel(time=slice(str(first_valid_year), str(last_valid_year)))

    # Now, ensure obs_hist and sim_hist cover the exact same time period.
    common_time_index = datasets['obs_hist'].time.to_index().intersection(datasets['sim_hist'].time.to_index())
    if len(common_time_index) == 0:
        raise ValueError("obs_hist and sim_hist have no overlapping time periods after trimming to full years.")

    datasets['obs_hist'] = datasets['obs_hist'].sel(time=common_time_index)
    datasets['sim_hist'] = datasets['sim_hist'].sel(time=common_time_index)

    obs_hist = datasets['obs_hist']
    sim_hist = datasets['sim_hist']
    sim_fut = datasets['sim_fut']

    return obs_hist, sim_hist, sim_fut


def assert_consistency_of_data_resolution(datasets):
    """
    Raises an assertion error if data are not of the same shape or cannot be aggregated to
    the same resolution. Otherwise, it will force data to have same spatial resolution via
    aggregation.

    Parameters
    ----------
    datasets: dict
        Dictionary with keys being the name of each input dataset, and values being the input datasets

    Returns
    -------
        obs_hist: xr.Dataset
            The input dataset (obs_hist), aggregated if needed to the most coarse input spatial data resolution.
        sim_hist: xr.Dataset
            The input dataset (sim_hist), aggregated if needed to the most coarse input spatial data resolution.
        sim_fut: xr.Dataset
            The input dataset (sim_fut), aggregated if needed to the most coarse input spatial data resolution.
        datasets: dict
            Dictionary with keys being the name of each input dataset, and values being the updated datasets

    """
    obs_hist = datasets['obs_hist']
    sim_hist = datasets['sim_hist']
    sim_fut = datasets['sim_fut']

    # Get the most coarse dimensions
    min_lat = min([obs_hist.sizes.get('lat'), sim_hist.sizes.get('lat'), sim_fut.sizes.get('lat')])
    min_lon = min([obs_hist.sizes.get('lon'), sim_hist.sizes.get('lon'), sim_fut.sizes.get('lon')])

    # For each dataset, aggregate to the most coarse dataset if possible
    for key, value in datasets.items():
        agg_lat = value.sizes.get('lat') / min_lat
        agg_lon = value.sizes.get('lon') / min_lon
        assert agg_lat == agg_lon, f'Data have differing shapes'
        assert agg_lat.is_integer(), f'Non-integer aggregation factor for {key}'
        agg_fact = int(agg_lat)
        if agg_fact > 1:
            print(f'Aggregating {key} by a factor of {agg_fact}')
            datasets[key] = value.coarsen(lat=agg_fact).mean().coarsen(lon=agg_fact).mean()

    # Save aggregated datasets
    obs_hist = datasets['obs_hist']
    sim_hist = datasets['sim_hist']
    sim_fut = datasets['sim_fut']

    return obs_hist, sim_hist, sim_fut, datasets


def adjust_bias(init_output, output_dir: str = None, clear_temp: bool = True, 
                day_file: str = None, month_file: str = None, encoding = None, 
                ba_attrs: dict = None, ba_attrs_mon: dict = None, variable_attrs: dict = None):
    """
    Does bias adjustment at every location of input data. Save data as NetCDF (if file name(s) supplied), and save diagnostic output file.

    Parameters
    ----------
    init_output: dict
        Dictionary of details relevant to Bias Adjustment, created during initialization
    output_dir: str
        Path to where we save the data
    clear_temp: bool
        Whether or not to clear temporary directory when done. Cleared by default.
    day_file: str
        Name of the output daily data .nc file. (Optional, don't need to save daily data)
    month_file: str
        Name of the output monthly data .nc file. (Optional, don't need to save monthly data)
    encoding: dict
        Parameter for to_netcdf function
    ba_attrs: dict
        Dictionary that contains the daily data global attributes to save in the NetCDF output file metadata.
    ba_attrs_mon: dict
        Dictionary that contains the monthly data global attributes to save in the NetCDF output file metadata.
    variable_attrs: dict
        Dictionary that contains the variable-specific attributes to save in the NetCDF output file metadata.

    Returns
    -------
    sim_fut_ba: xr.Dataset
        Temporal grid of adjusted observations
    unadjusted_array: xr.Dataset
        2D array (lat/lon), where each cell value is the number of windows which were left unadjusted at that lat/lon
    non_standard_array: xr.Dataset
        2D array (lat/lon), where each cell value is the number of windows which were adjusted using a non-default method
    """
    # Get details from initialization that we use multiple times
    temp_path = init_output['temp_path']
    variable = init_output['variable']
    params = init_output['params']
    days = init_output['days']
    month_numbers = init_output['month_numbers']
    years = init_output['years']

    # Read in data
    # TODO: Read in the .zarr (or maybe save originally) as the chunk sizes we'll be using for BA, after the re-gridding step in initialization
    obs_hist = xr.open_zarr(os.path.join(temp_path, 'obs_hist_init.zarr'))
    sim_hist = xr.open_zarr(os.path.join(temp_path, 'sim_hist_init.zarr'))
    sim_fut = xr.open_zarr(os.path.join(temp_path, 'sim_fut_init.zarr'))

    # --- Dask Optimization: Persist data in cluster memory ---
    # To avoid creating a large graph with repeated reads from disk, we first
    # load the intermediate Zarr datasets into the distributed memory of the
    # Dask cluster. This is a one-time operation.
    print("Persisting intermediate data in cluster memory...", flush=True)
    obs_hist, sim_hist, sim_fut = dask.persist(obs_hist, sim_hist, sim_fut)

    # Convert time helper DataArrays to NumPy arrays to pass as static kwargs.
    # This prevents Dask from trying to chunk them along spatial dimensions.
    days_np = {k: v.to_numpy() for k, v in days.items()}
    month_numbers_np = {k: v.to_numpy() for k, v in month_numbers.items()}
    years_np = {k: v.to_numpy() for k, v in years.items()}

    print("Applying bias adjustment function over all locations...", flush=True)
    sim_fut_ba_da, unadjusted_da, non_standard_da = xr.apply_ufunc(
        _one_loc_wrapper_for_ufunc,
        obs_hist[variable],
        sim_hist[variable],
        sim_fut[variable],
        input_core_dims=[
            ["time"], ["time"], ["time"]
        ],
        output_core_dims=[["time"], [], []],
        exclude_dims=set(("time",)),
        vectorize=True,  # Loop over non-core dims (lat, lon)
        dask="parallelized",
        output_dtypes=[sim_fut[variable].dtype, float, float],
        dask_gufunc_kwargs={"output_sizes": {"time": len(sim_fut.time)}},
        kwargs={
            "params": params,
            "days": days_np,
            "month_numbers": month_numbers_np,
            "years": years_np
        },
    )

    print("Bias adjustment graph constructed.", flush=True)

    # --- Finalization ---
    print("Constructing final bias-adjusted dataset...", flush=True)
    sim_fut_ba_da.name = variable
    sim_fut_ba = sim_fut_ba_da.to_dataset()
    # Assign coordinates to fix the missing datetime objects on the 'time' coordinate
    sim_fut_ba = sim_fut_ba.assign_coords(sim_fut.coords)

    # Copy variable attributes from original simulation data
    sim_fut_ba[variable].attrs = sim_fut[variable].attrs

    # Create xarray of diagnostic results
    unadjusted_da.name = 'unadjusted'
    non_standard_da.name = 'non_standard'
    diagnostic_dataset = xr.merge([unadjusted_da, non_standard_da])

    # --- Set up computations ---
    # Get lazy write jobs for the main output, if requested
    write_jobs = []
    if day_file or month_file:
        write_jobs = save_adjustment_nc(sim_fut_ba, init_output['input_calendar'], variable, output_dir, day_file, month_file, encoding, ba_attrs, ba_attrs_mon, variable_attrs)

    # The diagnostic dataset is small, so we can compute it along with the writes.
    # Create a list of all Dask objects to compute.
    computations = [diagnostic_dataset] + write_jobs

    # Trigger all computations (bias adjustment, aggregation, and writing to disk)
    print("Starting all computations (bias adjustment, writing to disk)...", flush=True)
    computed_results = dask.compute(*computations)
    print("All computations complete.", flush=True)

    # The first result in the tuple is the computed diagnostic dataset
    computed_diagnostic_dataset = computed_results[0]

    # Save diagnostics
    os.makedirs(os.path.join(output_dir, 'diagnostic'), exist_ok=True)
    diagnostic_dataset_path = os.path.join(output_dir, 'diagnostic', 'adjustment_status.nc')
    print(f"Writing diagnostic data to {diagnostic_dataset_path}", flush=True)
    computed_diagnostic_dataset.to_netcdf(diagnostic_dataset_path)

    # Clear the temporary directory. Optional but happens by default
    if clear_temp:
        try:
            shutil.rmtree(init_output['temp_path'])
        except OSError as e:
            print("Error: %s : %s" % (init_output['temp_path'], e.strerror))


def save_adjustment_nc(sim_fut_ba, input_calendar, variable, output_dir, day_file: str = None, month_file: str = None, encoding = None, 
                       ba_attrs: dict = None, ba_attrs_mon: dict = None, variable_attrs: dict = None):
    """
    Creates and returns lazy Dask jobs to save adjusted data to NetCDF files.

    Parameters
    ----------
    sim_fut_ba: xr.Dataset
        The bias adjusted dataset to save.
    input_calendar: str
        The calendar that the input datasets use. (ex. gregorian, noleap, 360_day)
    variable: str
        Name of the climate variable of the current dataset
    output_dir: str
        Path to where the NetCDF file will be created
    day_file: str
        Name of the daily data NetCDF file (optional)
    month_file: str
        Name of the monthly data NetCDF file (optional)
    encoding: dict
        Parameter for to_netcdf function which describes how the NetCDF data will be saved on disk.
    ba_attrs: dict
        Dictionary that contains the daily data global attributes to save in the NetCDF output file metadata.
    ba_attrs_mon: dict
        Dictionary that contains the monthly data global attributes to save in the NetCDF output file metadata.
    variable_attrs: dict
        Dictionary that contains the variable-specific attributes to save in the NetCDF output file metadata.

    Returns
    -------
    write_jobs: list
        A list of Dask delayed objects representing the file write operations.
    """
    # If attributes supplied, replace them
    if ba_attrs is not None:
        sim_fut_ba.attrs = ba_attrs    
    if variable_attrs is not None:
        sim_fut_ba[variable].attrs = variable_attrs

    sim_fut_ba = sim_fut_ba.transpose('time', 'lat', 'lon')

    # Prepare encoding for optimal writing. Use user's encoding if provided,
    # but add chunking and compression info for performance.
    output_encoding = encoding.copy() if encoding else {}
    if variable not in output_encoding:
        output_encoding[variable] = {}

    # Set chunk sizes to match Dask chunks for efficient I/O
    # The chunks are (time, lat, lon) after the transpose
    # .chunks is a tuple of tuples, but to_netcdf expects a tuple of ints.
    # We can take the first element of each inner tuple to define the chunk shape.
    #if sim_fut_ba[variable].chunks:
    #    output_encoding[variable]['chunksizes'] = tuple(chunk_dim[0] for chunk_dim in sim_fut_ba[variable].chunks if chunk_dim)

    # Try converting calendar back to input calendar
    try:
        sim_fut_ba = sim_fut_ba.convert_calendar(input_calendar)
    except AttributeError:
        warnings.warn('Unable to convert calendar. Continuing with default calendar.')

    write_jobs = []

    # If daily data is requested, write it out
    if day_file:
        sim_fut_ba_out = sim_fut_ba.load()
        daily_write_job = sim_fut_ba_out[['time', 'lat', 'lon', variable]].to_netcdf(
            os.path.join(output_dir, day_file),
            encoding=output_encoding,
            compute=False,
            engine='netcdf4'
        )
        print("Daily bias-adjusted data write job created.")
        write_jobs.append(daily_write_job)

    # If monthly, save monthly aggregation directly from the Dask array
    if month_file:
        print("Creating monthly mean graph...")
        sim_fut_ba_monthly = sim_fut_ba.resample(time='ME').mean('time')

        # If attributes supplied, set them
        if ba_attrs_mon is not None:
            sim_fut_ba_monthly.attrs = ba_attrs_mon
        if variable_attrs is not None:
            sim_fut_ba_monthly[variable].attrs = variable_attrs

        # Prepare encoding for the monthly file (chunks will be different)
        monthly_encoding = output_encoding.copy()
        #if sim_fut_ba_monthly[variable].chunks:
        #    monthly_encoding[variable]['chunksizes'] = tuple(chunk_dim[0] for chunk_dim in sim_fut_ba_monthly[variable].chunks if chunk_dim)

        # Write out
        sim_fut_ba_monthly = sim_fut_ba_monthly.load()
        monthly_write_job = sim_fut_ba_monthly[['time', 'lat', 'lon', variable]].to_netcdf(
            os.path.join(output_dir, month_file),
            encoding=monthly_encoding,
            compute=False,
            engine='netcdf4'
        )
        print("Monthly bias-adjusted data write job created.")
        write_jobs.append(monthly_write_job)

    return write_jobs


def adjust_bias_one_location(init_output, i_loc, clear_temp: bool = False, full_details: bool = True):
    """
    Bias adjusts one grid cell

    Parameters
    ----------
    init_output: dict
        Dictionary of details relevant to Bias Adjustment, created during initialization
    clear_temp: bool
        Whether or not to clear temporary directory when done. Left alone by default.
    i_loc: dict
        index of grid cell to bias adjust
    full_details: bool
        Should function return full details of run, or just the time series array

    Returns
    -------
    sim_fut_ba_loc: xarray.DataArray
        adjusted time series with times, lat and lon
    """
    # Get details from initialization that we use multiple times
    temp_path = init_output['temp_path']
    variable = init_output['variable']
    params = init_output['params']
    days = init_output['days']
    month_numbers = init_output['month_numbers']
    years = init_output['years']

    # Read in data
    obs_hist = xr.open_zarr(os.path.join(temp_path, 'obs_hist_init.zarr'))
    sim_hist = xr.open_zarr(os.path.join(temp_path, 'sim_hist_init.zarr'))
    sim_fut = xr.open_zarr(os.path.join(temp_path, 'sim_fut_init.zarr'))

    # Get data at one location
    obs_hist_loc = obs_hist[variable][i_loc]
    sim_hist_loc = sim_hist[variable][i_loc]
    sim_fut_loc = sim_fut[variable][i_loc]

    # Put in dictionary for easy iteration
    data_loc = {
        'obs_hist': obs_hist_loc.values,
        'sim_hist': sim_hist_loc.values,
        'sim_fut': sim_fut_loc.values
    }

    # If scaling using climatology, get upper bound for scaling
    ubc_ba = None
    ubcs = None
    if params.halfwin_ubc:
        ubcs = {
            'obs_hist': util.get_upper_bound_climatology(obs_hist_loc.values,
                                                            days['obs_hist'],
                                                            params.halfwin_ubc),
            'sim_hist': util.get_upper_bound_climatology(sim_hist_loc.values,
                                                            days['sim_hist'],
                                                            params.halfwin_ubc),
            'sim_fut': util.get_upper_bound_climatology(sim_fut_loc.values,
                                                        days['sim_fut'],
                                                        params.halfwin_ubc)
        }
        for key, value in data_loc.items():
            data_loc[key].values = util.scale_by_upper_bound_climatology(value.values, ubcs[key], divide=True)

        ubc_ba = util.ccs_transfer_sim2obs_upper_bound_climatology(ubcs, days)

    # Get long term mean over each time series using valid values
    long_term_mean = {
        'obs_hist': util.average_valid_values(obs_hist_loc.values, np.nan,
                                                params.lower_bound, params.lower_threshold,
                                                params.upper_bound, params.upper_threshold),
        'sim_hist': util.average_valid_values(sim_hist_loc.values, np.nan,
                                                params.lower_bound, params.lower_threshold,
                                                params.upper_bound, params.upper_threshold),
        'sim_fut': util.average_valid_values(sim_fut_loc.values, np.nan,
                                                params.lower_bound, params.lower_threshold,
                                                params.upper_bound, params.upper_threshold)
    }

    # Result, to be updated as adjustment is made
    result = sim_fut_loc.copy()

    # Get window centers for running window mode
    if params.step_size:
        window_centers = util.window_centers_for_running_bias_adjustment(days, params.step_size)
        result, _, _ = running_window_mode(result, window_centers, data_loc, days, years, long_term_mean, params)
    else:
        result, _, _ = month_to_month_mode(result, data_loc, month_numbers, years, long_term_mean, params)

    # If we scaled variable before, time to scale back
    if params.halfwin_ubc:
        result.values = util.scale_by_upper_bound_climatology(result.values,
                                                                ubc_ba,
                                                                divide=False)
        obs_hist_loc.values = util.scale_by_upper_bound_climatology(obs_hist_loc.values,
                                                                    ubcs['obs_hist'],
                                                                    divide=False)
        sim_hist_loc.values = util.scale_by_upper_bound_climatology(sim_hist_loc.values,
                                                                    ubcs['sim_hist'],
                                                                    divide=False)
        sim_fut_loc.values = util.scale_by_upper_bound_climatology(sim_fut_loc.values,
                                                                    ubcs['sim_fut'],
                                                                    divide=False)

    # Return resulting array with extra details if requested
    if full_details:
        return olo.BaLocOutput(result, sim_fut_loc, obs_hist_loc, sim_hist_loc, variable, params)

    # Return just resulting array if extra details not requested
    return result
