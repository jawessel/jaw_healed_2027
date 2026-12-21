"""Module for working with the Pangeo database.

This module contains functions that are useful for interacting with the Pangeo data base.
See https://pangeo.io/index.html for more details on Pangeo.
"""

import pyproj
import os
import sys
import fsspec
import intake
import xarray as xr
from tqdm import tqdm

proj_data_dir = os.path.join(sys.prefix, 'share', 'proj')
if os.path.exists(proj_data_dir):
    pyproj.datadir.set_data_dir(proj_data_dir)


def fetch_pangeo_table():
    """
    Fetch the Pangeo CMIP6 archive table of contents as a pandas DataFrame.

    Retrieve a copy of the Pangeo CMIP6 archive contents, which includes information
    about the available models, sources, experiments, ensembles, and more.

    :return: A pandas DataFrame with details on the datasets available for download from Pangeo.
    """
    # The url path that contains to the pangeo archive table of contents.
    url = "https://storage.googleapis.com/cmip6/pangeo-cmip6.json"
    out = intake.open_esm_datastore(url)

    return out.df


def fetch_nc(zstore: str):
    """
    Extract data for a single file from Pangeo.

    :param zstore: The location of the CMIP6 data file on Pangeo.
    :type zstore: str
    :return: An xarray Dataset containing CMIP6 data downloaded from Pangeo.
    """
    print(f"Fetching: {zstore}")

    # Function to update the progress bar
    def update_progress_bar(mapper, bar):
        keys = list(mapper.keys())

        for key in keys:
            _ = mapper[key]  # Trigger the actual read
            bar.update(1)

    # Create a file system mapper
    mapper = fsspec.get_mapper(zstore)

    # Initialize the progress bar
    with tqdm(total=len(mapper.keys()), desc="Downloading file components: ") as bar:
        update_progress_bar(mapper, bar)

    # Open the dataset
    ds = xr.open_zarr(mapper)
    ds.sortby("time")

    return ds

def fetch_nc_fixattempt(zstore: str):
    """
    Extract data from Pangeo, automatically combining split time chunks
    (e.g., 2015-2100 and 2101-2300) into a single continuous Dataset.

    :param zstore: The location of the CMIP6 data file on Pangeo.
    :type zstore: str
    :return: An xarray Dataset containing combined CMIP6 data.
    """
    # 1. Fetch the main catalog dataframe
    df = fetch_pangeo_table()
    
    # 2. Identify the specific model metadata for the passed zstore
    matching_row = df[df['zstore'] == zstore]
    if matching_row.empty:
        print(f"Warning: {zstore} not found in catalog dataframe. Opening standalone.")
        mapper = fsspec.get_mapper(zstore)
        return xr.open_zarr(mapper).sortby("time")
        
    row = matching_row.iloc[0]
    
    # 3. Find ALL zstore chunks matching this exact experiment run
    all_chunks = df[
        (df['source_id'] == row['source_id']) &
        (df['experiment_id'] == row['experiment_id']) &
        (df['member_id'] == row['member_id']) &
        (df['table_id'] == row['table_id']) &
        (df['variable_id'] == row['variable_id'])
    ]
    
    zstore_list = all_chunks['zstore'].tolist()
    print(f"Found {len(zstore_list)} sequential time chunk(s) for this run.")
    
    # 4. Initialize and map all the files
    mappers = [fsspec.get_mapper(zs) for zs in zstore_list]
    
    # 5. Open and concatenate all chunks along the time dimension
    print("Opening and combining Zarr stores...")
    ds = xr.open_mfdataset(
        mappers, 
        engine='zarr', 
        combine='nested', 
        concat_dim='time'
    )
    
    return ds.sortby("time")