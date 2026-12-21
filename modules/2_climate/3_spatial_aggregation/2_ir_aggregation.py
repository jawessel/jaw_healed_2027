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
import sys


if __name__ == "__main__":

    scen = sys.argv[1]
    esm = sys.argv[2]
    v = sys.argv[3]
    bias_adj = sys.argv[4]
    n=45

    inpath = f"./temp/"
    for t in range(n):
        cfiles = [f"./temp/{scen}_{esm}_{v}_dens_wt/t{i}.nc" for i in range((1000*t)+1,(1000*(t+1))+1)]
        cfiles = [i for i in cfiles if os.path.isfile(i)]
        agg1000file = f"./temp2/{bias_adj}_ir_agg_stitched_{esm}_{v}_{scen}{str(t+1)}.nc"
        
        if os.path.isfile(agg1000file):
            print(str(t+1),': batch',(1000*t)+1,'to',(1000*(t+1)),'already done; skipping')
    
        elif (len(cfiles) == 0):
            print(str(t+1),': warning: batch',(1000*t)+1,'to',(1000*(t+1)),'has no files to process')
    
        elif (len(cfiles) < 1000) & (t != n-1): # still double check the last t afterwards to make sure it has all the files it should (165)
            print(str(t+1),': warning: batch',(1000*t)+1,'to',(1000*(t+1)),'has length < 1000; skipping')
    
        elif (len(cfiles) < 165) & (t == n-1):
            print(str(t+1),': warning: final batch has length < 165; skipping')
    
        else:
            print(str(t+1),': processing batch',(1000*t)+1,'to',(1000*(t+1)))
            ds = xr.open_mfdataset(cfiles, combine='nested', concat_dim='time')
            ds = ds.compute()
            ds.to_netcdf(agg1000file)
    
            if os.path.isfile(agg1000file):
                print(str(t+1),': removing individual files in batch',(1000*t)+1,'to',(1000*(t+1)))
                for file_path in cfiles:
                    if os.path.exists(file_path):
                        os.remove(file_path)
    
    # agg from sets of 1000 to single netcdf (needs > 16GB RAM but 32 is enough)
    c1000files = [f"./temp2/{bias_adj}_ir_agg_stitched_{esm}_{v}_{scen}{i}.nc" for i in range(1,n+1)]
    c1000files = [i for i in c1000files if os.path.isfile(i)]
    if len(c1000files) == n:
        print('all files aggregated, combining into single output')
        ds = xr.open_mfdataset(c1000files, combine='nested', concat_dim='time')
        ds = ds.compute()
        ds.to_netcdf(f"../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/daily/{scen}/{bias_adj}_ir_agg_stitched_{esm}_{v}_{scen}.nc")
        ds_annual_means = ds.groupby("time.year").mean(dim="time")
        ds_annual_means.to_netcdf(f"../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/annual/{scen}/{bias_adj}_ir_agg_stitched_{esm}_{v}_ann_{scen}.nc")
        
        if os.path.isfile(f"../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/daily/{scen}/{bias_adj}_ir_agg_stitched_{esm}_{v}_{scen}.nc"):
            if os.path.isfile(f"../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/annual/{scen}/{bias_adj}_ir_agg_stitched_{esm}_{v}_ann_{scen}.nc"):
                print('removing constituent files')
                for file_path in c1000files:
                    if os.path.exists(file_path):
                        os.remove(file_path)
                if os.path.exists(f"./temp/{scen}_{esm}_{v}_dens_wt"):
                    if not os.listdir(f"./temp/{scen}_{esm}_{v}_dens_wt"):
                        os.rmdir(f"./temp/{scen}_{esm}_{v}_dens_wt")
    else:
        print(len(c1000files),'batches completed out of',n,'\n')