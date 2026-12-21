import pandas as pd
import numpy as np
import os
import xarray as xr
import sys

# function to get grid cell areas
from pyproj import Geod

def calc_grid_areas(ds, lat_name='lat', lon_name='lon'):
    geod = Geod(ellps="WGS84")    # initialize WGS84
    
    lat, lon = ds[lat_name].values, ds[lon_name].values
    areas = np.zeros_like(lat, dtype=float)
    
    # assume regular grid to compute cell edges
    dlat = np.abs(np.diff(lat)[0]) if len(lat) > 1 else 1.0
    dlon = np.abs(np.diff(lon)[0]) if len(lon) > 1 else 1.0

    for i, l in enumerate(lat):
        lats = [l - dlat/2, l + dlat/2, l + dlat/2, l - dlat/2] # corners of grid cell
        lons = [lon[0] - dlon/2, lon[0] - dlon/2, lon[0] + dlon/2, lon[0] + dlon/2]
        area, _ = geod.polygon_area_perimeter(lons, lats)
        areas[i] = abs(area) # in m^2
        
    # broadcast latitude areas to match grid shape
    area_da = xr.DataArray(areas[:, np.newaxis] * np.ones((len(lat), len(lon))),
                           coords=[ds[lat_name], ds[lon_name]], dims=[lat_name, lon_name])
    
    ds['cell_area'] = area_da
    ds['cell_area'].attrs['units'] = 'm2'
    return ds

# note: updated lines 788 and 793 in emissions_downscaling/code/parameters/gridding_functions.R to accept 2xx5 years
# note: updated ./input/gridding/gridding-mappings/proxy_mapping_CEDS9.csv to accept 2xx5 years



gcam_scenario = sys.argv[1]

inpath = f'../../../intermediate_model_outputs/3_air_quality/emissions_downscaling/module-C/{gcam_scenario}_mtfr/'
outpath = f'../../../intermediate_model_outputs/3_air_quality/emissions_downscaling/module-C/formatted_{gcam_scenario}_mtfr/'
os.makedirs(outpath, exist_ok=True)

sectors = {0:'agr', 1:'ene', 2:'ind', 3:'tra', 4:'rco', 5:'slv', 6:'wst', 7:'shp'}
ceds_sector_names = {0:'Agriculture', 1:'Energy', 2:'Industrial', 3:'Transportation', 4:'Residential, Commercial, Other',
                     5:'Solvents production and application', 6:'Waste', 7:'International Shipping'}

pm_coef = {0:1.8, 1:1.3, 2:1.3, 3:1.3, 4:1.8, 5:1.8, 6:1.8, 7:1.3}
#pm_coef = {0:1.3, 1:1.3, 2:1.3, 3:1.3, 4:1.3, 5:1.3, 6:1.3, 7:1.3}
#pm_coef = {0:1.8, 1:1.8, 2:1.8, 3:1.8, 4:1.8, 5:1.8, 6:1.8, 7:1.8}

inmap_pollutants = {'NMVOC':'VOC','NOx':'NOx','SO2':'SOx','NH3':'NH3','CH4':'CH4','CO':'CO','BC':'BC','OC':'OC'}

all_files = [i for i in os.listdir(inpath) if '.nc' in i]
bioburn_files = [i for i in all_files if 'openburning_' in i]
anthro_files = [i for i in all_files if 'em-anthro' in i]






# lists for each sectors emissions, to populate while iterating over pollutant files
sector_emissions = [[] for i in range(8)]
for file in anthro_files:
    ds = xr.open_dataset(inpath+file)
    dvar = file.split('_')[0].replace('-','_')
    pollutant = dvar.split('_')[0]
    new_dvar = inmap_pollutants[pollutant]
    ds = ds.groupby('time.year').mean('time') # take average mass flux over whole year
    ds_area = calc_grid_areas(ds) # calculate grid cell areas
    ds_area['annual_sum'] = ds_area[dvar] * ds_area['cell_area'] * (3600*24*365) # convert to kg/yr
    for s in range(len(sector_emissions)): 
        sector_emissions[s].append(ds_area.sel(sector=s)['annual_sum'].rename(new_dvar))


# create xarray datasets for each sector, and compute PM2.5 from BC & OC
sector_ds = []
for s in range(len(sector_emissions)):
    sector_ds.append(xr.merge([i for i in sector_emissions[s]],compat='no_conflicts'))
    sector_ds[s]['PM2_5'] = (sector_ds[s]['BC'] + (sector_ds[s]['OC'] * pm_coef[s]) * 1.1)
    sector_ds[s]['PM2_5'].attrs.update({'long_name':'Primary PM2.5 computed from anthropogenic BC and OC'})
    sector_ds[s] = sector_ds[s].drop_vars(['BC','OC'])
    sector_ds[s].attrs.update({'long_name':'Sectoral anthropogenic emissions','processing':'Extracted monthly mean fluxes, averaged over time, and converted from kg m-2 s-1 to kg year-1 per grid cell.',
                               'units':'kg year-1', 'ceds_sector_index': s, 'ceds_sector_name': ceds_sector_names[s], 'ceds_sector_abbrev': sectors[s]})


# split into individual years and write new netcdf files for plugging into InMAP global
for s in range(len(sector_ds)):
    years = sector_ds[s].year.values
    for yr in years:
        os.makedirs(f'{outpath}{yr}',exist_ok=True)
        sector_ds[s].sel(year=yr).drop_vars(['year','sector']).assign_attrs(year=yr).to_netcdf(f'{outpath}{yr}/ceds_{sectors[s]}.nc',engine='scipy')






### now for bioburn files ###
bb_emissions = []
for file in bioburn_files:
    ds = xr.open_dataset(inpath+file)
    dvar = file.split('_')[0].replace('-','_')
    pollutant = dvar.split('_')[0]
    new_dvar = inmap_pollutants[pollutant]
    ds = ds.groupby('time.year').mean('time') # take average mass flux over whole year
    ds_area = calc_grid_areas(ds) # calculate grid cell areas
    ds_area['annual_sum'] = ds_area[dvar] * ds_area['cell_area'] * (3600*24*365) # convert to kg/yr
    bb_emissions.append(ds_area['annual_sum'].rename(new_dvar))


# create xarray datasets for each sector, and compute PM2.5 from BC & OC
bb_ds = xr.merge([i for i in bb_emissions],compat='no_conflicts')
bb_ds['PM2_5'] = (bb_ds['BC'] + (bb_ds['OC'] * pm_coef[0]) * 1.1)
bb_ds['PM2_5'].attrs.update({'long_name':'Primary PM2.5 computed from BC and OC'})
bb_ds = bb_ds.drop_vars(['BC','OC'])
bb_ds.attrs.update({'long_name':'Total Open Burning Emissions for InMAP bioburn input.','processing':'Extracted monthly mean fluxes, averaged over time, and converted from kg m-2 s-1 to kg year-1 per grid cell. PEAT not captured.',
                    'units':'kg year-1', 'ceds_sector_name': 'Agricultural Waste Burning, Grassland Burning, Forest Burning', 'ceds_sector_abbrev': 'AGRI/AWB, FRTB, SAVA/GRSB'})


# split into individual years and write new netcdf files for plugging into InMAP global
years = bb_ds.year.values
for yr in years:
    os.makedirs(f'{outpath}{yr}',exist_ok=True)
    bb_ds.sel(year=yr).drop_vars(['year']).assign_attrs(year=yr).to_netcdf(f'{outpath}{yr}/bioburn.nc',engine='scipy')












