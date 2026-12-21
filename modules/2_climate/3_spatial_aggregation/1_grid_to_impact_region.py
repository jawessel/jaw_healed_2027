import pyproj
import os
import pandas as pd
import numpy as np
from matplotlib import pyplot as plt
import geopandas as gpd
from shapely.geometry import Polygon
import xarray as xr
import xagg as xa
import cartopy
import cmocean
from pyproj import CRS
import sys


if __name__ == "__main__":

    s = sys.argv[1]
    print(s)

    esm = sys.argv[2]
    v = sys.argv[3]
    bias_adj = sys.argv[4]

    i = int(sys.argv[5]) * 200

    outdir = f'./temp/{s}_{esm}_{v}_dens_wt/'
    os.makedirs(outdir, exist_ok=True)

    cfiles = [f'{outdir}/t{str(t+1)}.nc' for t in range(i,i+200)]
    cfiles = [f for f in cfiles if os.path.isfile(f)]

    aggfile = f'./temp2/{bias_adj}_ir_agg_stitched_{esm}_{v}_{s}{((i) // 1000) + 1}.nc'

    if len(cfiles) < 200 and not os.path.isfile(aggfile):

        xa.set_options(impl='dot_product')

        IR_shp = gpd.read_file('../input_data/impact_regions/fixed_ir.shp')
        if bias_adj=='bapgf_dens_wt':
            ba = xr.open_dataset(f'../../../intermediate_model_outputs/2_climate/tas_output_data/2_bias_corrected/{s}/{v}_sim_fut_bapgf_day_coarse_{esm}_{s}_1980-2100.nc')
        else:
            ba = xr.open_dataset(f'../../../intermediate_model_outputs/2_climate/tas_output_data/1_stitched/stitched_{esm}_{v}_{s}.nc')

        times = ba.time.values
        print('stitched data read', flush=True)

        # population density weights (landscan)
        pdw = pd.read_csv('../input_data/landscan_pop_dens.csv')
        pdw = pdw.set_index(['lat','lon'])['pop'].to_xarray()

        with xa.set_options(silent=True):
            weightmap = xa.pixel_overlaps(ba, IR_shp, weights=pdw)
        print('wm run', flush=True)

        xa.set_options(impl='for_loop')

        for t in range(i,i+200):
            if t <= len(times):
                if os.path.isfile(f'{outdir}/t{str(t+1)}.nc'):
                    print('file exists.')
                else:
                    aggi = xa.aggregate(ba.isel(time=t),weightmap)

                    tx = aggi.to_dataset()
                    tx = tx.drop_vars(['gadmid','color','ISO','AREA','PERIMETER'])
                    tx = tx.assign_coords({'hierid':tx['hierid']})
                    tx = tx.assign_coords({'time':times[t]})
                    tx = tx.compute()
                    ex = tx.expand_dims(dim="time")
                    ex.to_netcdf(f'{outdir}/t{str(t+1)}.nc')

                print(str(t+1), flush=True)

        print(s, flush=True)

    else:
        print('skipping all - already done')