import os
import pyproj
import pandas as pd
import numpy as np
from matplotlib import pyplot as plt
import geopandas as gpd
from shapely.geometry import Polygon
import xarray as xr
import xagg as xa
#import cartopy
#import cmocean
from pyproj import CRS
import dask
from dask.distributed import Client, LocalCluster


cfiles = ["./tas2/tas_daily_1948-1968.nc","./tas2/tas_daily_1969-1989.nc","./tas2/tas_daily_1990-2010.nc","./tas2/tas_daily_2011-2016.nc"]
ds = xr.open_mfdataset(cfiles)
ds.to_netcdf(f"./tas_daily_1948-2016.nc",encoding={'tas': {'zlib': True, 'complevel': 5, 'shuffle': True}})
