"""This script preps stitches to run on a cluster login node, as online access (downloading tas data) is often blocked on compute nodes. Activate conda environment before running."""

import pyproj
import sys

#from pathlib import Path
#ext_site_pkg = Path("./package_files/").resolve()
#if str(ext_site_pkg) not in sys.path:
#   sys.path.append(str(ext_site_pkg))
#import stitches

import stitches
import stitches.fx_processing as fxp
import os
import importlib
import warnings

import numpy as np
import pandas as pd

proj_data_dir = os.path.join(sys.prefix, 'share', 'proj')
if os.path.exists(proj_data_dir):
    pyproj.datadir.set_data_dir(proj_data_dir)
else:
    warnings.warn(f"PROJ data directory not found at {proj_data_dir}. Relying on pyproj to find it.")

# code adapted from https://jgcri.github.io/stitches/getting-started/quickstarter.html
# and https://github.com/JGCRI/climate_integration_metarepo/tree/main/code/python


# Name of the current experiment directory
run_directory = 'GCAM82_reference'
# Model for archive data
esms = ['CESM2-WACCM']

# Variables
variables = ['tas'] #['tasmin','tasmax']#,'hurs','sfcWind','rsds','rlds']
chunk_sizes = 1
# Scenarios
# check fx_recipe.remove_duplicates() to adjust duplicate strategy
# also check fx_recipe.permute_stitching_recipes() for "if ('srm' in exp):" line

# recommended to split scenario list into smaller chunks if needed
scenarios = ['reference','reference_srm','ghg_constr_incLUC_limCCS_strong_15C','ghg_constr_incLUC','ghg_constr_incLUC_limCCS_strict',
		'ghg_constr_incLUC_os0','ghg_constr_incLUC_os1','ghg_constr_incLUC_os2','ghg_constr_incLUC_os3',
		'reference_srm15','reference_srm10','reference_srm05','reference_srmd','reference_srmp']

output_path = '../../../../intermediate_model_outputs/2_climate/tas_output_data/1_stitched/'

# Read in tas trajectories data
trajectories_data = pd.read_csv(os.path.join('./input/trajectories.csv'))

data = pd.read_csv('./input/matching_archive_staggered.csv')

# Subset the data to use chunks starting at 2100 and going back in X year intervals
end_yr_vector = np.arange(2100,1850,-1)
data = fxp.subset_archive(staggered_archive = data, end_yr_vector = end_yr_vector)

### Iterate through each requested ESM and Experiment/Scenario
for i, esm in enumerate(esms):
    for j, scenario in enumerate(scenarios):

        print(f'{esm} with scenario {scenario} being saved to {output_path}')

        # subset archive data
        model_data = data.loc[(data['model'] == esm)&(data['start_yr'] >= (1950*(esm=='NESM3')))&(data['experiment'].str.contains('ssp'))].copy() # if esm==NESM3, must set start_yr to be 1950 or later. has no effect otherwise

        if esm=='UKESM1-0-LL': # custom filters for UKESM due to some ensemble members not available for tasmin/tasmax at daily res
            model_data = model_data.loc[~(model_data['ensemble'].isin(['r3i1p1f2','r4i1p1f2','r13i1p1f2']))].copy()
        if esm=='CMCC-ESM2': # custom filters for CMCC due to some ensemble members not available for tasmin/tasmax at daily res
            model_data = model_data.loc[~(model_data['experiment']=='ssp534-over')].copy()
        if esm=='CESM2-WACCM' and len(variables)>1: # custom filters for CESM2-WACCM due to some ensemble members not available for tasmin/tasmax at daily resolution. (has no effect if just grabbing tas)
            model_data = model_data.loc[~(model_data['experiment'].isin(['historical','ssp534-over','ssp370']))].copy()
            model_data = model_data.loc[(~((model_data['experiment']=='ssp245')&(model_data['ensemble']=='r1i1p1f1')))].copy()
            model_data = model_data.loc[(~((model_data['experiment']=='ssp585')&(model_data['ensemble']=='r2i1p1f1')))].copy()

	#if setting specific filter
        #model_data = data.loc[(data['model'] == esm)&(data['experiment'] == 'ssp119')].copy()

        # get trajectory data for the given scenario
        time_series_df = trajectories_data[['year', scenario]].dropna()
        tas_time_series = np.array(time_series_df.iloc[:,1].values)
        years = np.array(time_series_df.iloc[:,0].values).astype(int)

        # Interpolate data if needed
        def interp(years, values):
            min_year = min(years); max_year = max(years)
            new_years = np.arange(min_year, max_year+1)
            new_values = np.zeros(len(new_years))

            for index, year in enumerate(new_years):
                if np.isin(year, years):
                    new_values[index] = values[year == years][0]
                else:
                    less_year = max(years[year > years])
                    more_year = min(years[year < years])
                    less_value = values[np.where(less_year == years)[0][0]]
                    more_value = values[np.where(more_year == years)[0][0]]
                    p = (year - less_year)/(more_year - less_year)
                    new_values[index] = p * more_value + (1-p) * less_value
            return new_years, new_values
        
        years, temps = interp(years, tas_time_series)
        interped_data = pd.DataFrame({'year': years, 'value': temps})

        # Format data into STITCHES format
        def format_data_for_stitches(interped_data, experiment):
            # Variable, model, ensemble, experiment columns
            interped_data['variable'] = 'tas'
            interped_data['model'] = experiment
            interped_data['ensemble'] = experiment
            interped_data['experiment'] = experiment
            interped_data['unit'] = 'degC change from avg over 1995~2014'
            # Convert to tas anomaly defined from mean between 1995-2014
            interped_data.value = interped_data.value - np.mean(interped_data.value[(interped_data.year <= 2014) & (interped_data.year >= 1995)])
            # Sort columns
            formatted_traj = interped_data[['variable', 'unit', 'experiment', 'ensemble', 'model', 'year', 'value']]
            return formatted_traj
        
        formatted_data = format_data_for_stitches(interped_data, scenario)
        # subset years if only making partial recipe
        #formatted_data = formatted_data[formatted_data.year>2090].copy().reset_index(drop=True)

        # Smooth then Chunk data (skipping smoothing as Hector time series are already smooth)
        #formatted_data = fxp.calculate_rolling_mean(formatted_data, size=31)
        target_chunk = fxp.chunk_ts(formatted_data, n=chunk_sizes)
        target_data = fxp.get_chunk_info(target_chunk)

        # Make Recipe. Can change N_matches, tol (default is 0.06 in stitches quickstart)
        stitches_recipe = stitches.make_recipe(target_data, model_data, tol=0.0, N_matches=1, res='day', reproducible=True, non_tas_variables=[i for i in variables if i != 'tas'])
        # Make sure last period has same length in archive and target
        last_period_length = stitches_recipe['target_end_yr'].values[-1] - stitches_recipe['target_start_yr'].values[-1]
        asy = stitches_recipe['archive_start_yr'].values
        asy[-1] = stitches_recipe['archive_end_yr'].values[-1] - last_period_length
        stitches_recipe['archive_start_yr'] = asy.copy()
        stitches_recipe['stitching_id'] = scenario

        # subset years if only downloading part of recipe
        #stitches_recipe = stitches_recipe[stitches_recipe.target_start_yr<=2040].copy().reset_index(drop=True)

        print(stitches_recipe)

        recipe_location = "./recipes/stitched_" + esm + "_" + variables[0] + "_" + scenario + "_recipe.csv"
        stitches_recipe.to_csv(recipe_location, index=False)

        # Generate STITCHED data for ESM and Experiment
        outputs = stitches.gridded_stitching(output_path, stitches_recipe)
