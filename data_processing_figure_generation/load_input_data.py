import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os
import re
import itertools
import matplotlib.colors as mcolors
from matplotlib.ticker import FormatStrFormatter
import matplotlib as mpl
from mpl_toolkits.axes_grid1 import make_axes_locatable
#import imageio
#from pandas.api.types import CategoricalDtype
#from shapely.geometry import Polygon, mapping
from matplotlib.lines import Line2D
import matplotlib.ticker as ticker
from matplotlib.patches import ArrowStyle
from matplotlib.patches import FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.transforms as transforms
import xarray as xr

import matplotlib.patches as mpatches
from matplotlib.axes import Axes
from matplotlib.projections import register_projection

import geopandas as gpd
import cartopy.crs as ccrs
import cartopy.feature as cfeature

'''
In figure notebook, make sure to call:
from load_input_data import *

Then build inputs with, e.g.:
p = load_exogenous_inputs()
get_pop_df(p) # this would add new attributes to p etc.
'''

class scenario_params():
    '''
    reads in inputs and does minor processing
    '''
    def __init__(self):
        # paths etc.
        self.outpath = '../intermediate_model_outputs/1_iam/gcam_queried_scenarios/' # path to GCAM queries
        self.figure_path = './figures/'
        self.si_figure_path = './si_figures/'
        self.ann_yrs = np.arange(2015,2101)
        self.ann_yrs_t = np.arange(2019,2101)
        self.esm = 'CESM2-WACCM'
        self.ssp = 'SSP2'

        # current focus scenarios
        self.scens = ['reference','reference_srm','ghg_constr_incLUC_limCCS_strict']
        self.scen_dict = {'reference':'Base case','reference_srm':'SRM','ghg_constr_incLUC_limCCS_strict':'Emissions reduction'}

        self.style_df = pd.DataFrame({'scenario':self.scens,
                                      'label':[self.scen_dict[s] for s in self.scens],
                                      'color':['k','tab:orange','tab:blue'],
                                      'dashes':['',(4,4),''],
                                      'linestyle':['-','--','-'],
                                      'linewidth':[2.5]*len(self.scens)})

        self.hue_order = ['Emissions reduction','Base case','SRM'] # plots in this order, so the last entry will be on top
        self.legend_order = ['Base case','SRM','Emissions reduction'] # legend in this order, so the first entry will be on top



class ext_scenario_params():
    '''
    reads in inputs and does minor processing
    '''
    def __init__(self):
        # paths etc.
        self.outpath = '../intermediate_model_outputs/1_iam/gcam_queried_scenarios/' # path to GCAM queries
        self.figure_path = './figures/'
        self.si_figure_path = './si_figures/'
        self.ann_yrs = np.arange(2015,2101)
        self.ann_yrs_t = np.arange(2019,2101)
        self.esm = 'CESM2-WACCM'
        self.ssp = 'SSP2'

        # extended variant scenarios
        self.scens = ['reference','reference_srm','ghg_constr_incLUC','ghg_constr_incLUC_limCCS_strict',
                      'reference_srm15','reference_srm10','reference_srm05','reference_srmp','reference_srmd',
                      'ghg_constr_incLUC_os0','ghg_constr_incLUC_os1','ghg_constr_incLUC_os2','ghg_constr_incLUC_os3']

        self.scen_dict = {'reference':'Base case','reference_srm':'SRM','ghg_constr_incLUC':'CDR reliant','ghg_constr_incLUC_limCCS_strict':'Emissions reduction',
                          'reference_srm15':'SRM 1.5°C','reference_srm10':'SRM 1°C','reference_srm05':'SRM 0.5°C','reference_srmp':'SRM with phaseout','reference_srmd':'SRM with delay',
                          'ghg_constr_incLUC_os0':'Fast decarbonization','ghg_constr_incLUC_os1':'Mild overshoot','ghg_constr_incLUC_os2':'Moderate overshoot','ghg_constr_incLUC_os3':'High overshoot'}

        self.hue_order = ['reference','reference_srm','reference_srm15','reference_srm10','reference_srm05','reference_srmp','reference_srmd',
                          'ghg_constr_incLUC_os0','ghg_constr_incLUC_os1','ghg_constr_incLUC_os2','ghg_constr_incLUC_os3',
                          'ghg_constr_incLUC','ghg_constr_incLUC_limCCS_strict']

        self.legend_order = ['reference','reference_srm','reference_srm15','reference_srm10','reference_srm05','reference_srmp','reference_srmd',
                             'ghg_constr_incLUC_os0','ghg_constr_incLUC_os1','ghg_constr_incLUC_os2','ghg_constr_incLUC_os3',
                             'ghg_constr_incLUC','ghg_constr_incLUC_limCCS_strict']

        self.style_df = pd.DataFrame({'scenario':self.scens,
                                      'label':[self.scen_dict[s] for s in self.scens],
                                      'color':['k','tab:orange','tab:blue','tab:blue',
                                               'tab:orange','tab:orange','tab:orange','tab:orange','tab:orange',
                                               'tab:blue','tab:blue','tab:blue','tab:blue'],
                                      'sizes':[200,200,200,200,100,100,100,100,100,100,100,100,100],
                                      'linewidth':[2.5]*len(self.scens)})



class load_mappers():
    '''
    reads in mapping files and does minor processing
    '''
    def __init__(self):
        
        self.mpath = './mapping/'

        self.gwp_map = pd.read_csv(f'{self.mpath}ghg_to_co2e.csv')

        self.wb_map = pd.read_csv(f'{self.mpath}wb_iso_to_lending_group_fy2026.csv').rename(columns={'Code':'iso'})

        self.common_iso = ['AFG', 'AGO', 'FIN', 'ALB', 'ARE', 'ARG', 'ARM', 'AUS', 'AUT', 'AZE', 'BDI', 'BEL', 'BEN', 'BFA', 'BGD', 'BGR', 'BHR', 'BHS',
                           'BIH', 'BLR', 'BLZ', 'BOL', 'BRA', 'BRB', 'BRN', 'BTN', 'BWA', 'CAF', 'CAN', 'CHE', 'CHL', 'CHN', 'CIV', 'CMR', 'COD', 'COG',
                           'COL', 'COM', 'CPV', 'CRI', 'CUB', 'CYP', 'CZE', 'DEU', 'DJI', 'DNK', 'DOM', 'DZA', 'ECU', 'EGY', 'ERI', 'ESP', 'EST', 'ETH',
                           'FJI', 'FRA', 'FSM', 'GAB', 'GBR', 'GEO', 'GHA', 'GIN', 'GMB', 'GNB', 'GNQ', 'GRC', 'GRD', 'GTM', 'GUY', 'HND', 'HRV', 'HTI',
                           'HUN', 'IDN', 'IND', 'IRL', 'IRN', 'IRQ', 'ISL', 'ISR', 'ITA', 'JAM', 'JOR', 'JPN', 'KAZ', 'KEN', 'KGZ', 'KHM', 'KIR', 'KOR',
                           'KWT', 'LAO', 'LBN', 'LBR', 'LBY', 'LCA', 'LKA', 'LSO', 'LTU', 'LUX', 'LVA', 'MAR', 'MDA', 'MDG', 'MDV', 'MEX', 'MKD', 'MLI',
                           'MLT', 'MMR', 'MNE', 'MNG', 'MOZ', 'MRT', 'MUS', 'MWI', 'MYS', 'NAM', 'NER', 'NGA', 'NIC', 'NLD', 'NOR', 'NPL', 'NZL', 'OMN',
                           'PAK', 'PAN', 'PER', 'PHL', 'PNG', 'POL', 'PRI', 'PRK', 'PRT', 'PRY', 'PSE', 'QAT', 'ROM', 'RUS', 'RWA', 'SAU', 'SDN', 'SEN',
                           'SLB', 'SLE', 'SLV', 'SOM', 'SRB', 'SSD', 'STP', 'SUR', 'SVK', 'SVN', 'SWE', 'SWZ', 'SYC', 'SYR', 'TCD', 'TGO', 'THA', 'TJK',
                           'TKM', 'TLS', 'TON', 'TTO', 'TUN', 'TUR', 'TWN', 'TZA', 'UGA', 'UKR', 'USA', 'URY', 'UZB', 'VCT', 'VEN', 'VNM', 'VUT', 'WSM',
                           'YEM', 'ZAF', 'ZMB', 'ZWE', 'KOS']




class load_exogenous_inputs():
    '''
    reads in inputs and does minor processing
    '''
    def __init__(self, scenarioParamsObj):
        p = scenarioParamsObj

        # population by country
        pop_df = pd.read_csv('../modules/4_health_impacts/pm25_mortality/data_inputs/SSP_data/pop_propn_ssp_country_age.csv')
        pop_df = pop_df[pop_df.Scenario=='SSP2'].rename(columns={'ISO':'sbRgnAl','grp_pop_millions':'total_pop','Year':'year'})[['sbRgnAl','year','total_pop']].copy()
        pop_df['sbRgnAl'] = pop_df['sbRgnAl'].str.upper()
        pop_df = pop_df.groupby(['sbRgnAl','year'],as_index=False).sum()
        gpop = pop_df.drop(columns='sbRgnAl').groupby(['year'],as_index=False).sum().rename(columns={'total_pop':'global_pop'})
        pop_df = pop_df.merge(gpop, on='year', how='left')
        pop_df['propn'] = pop_df['total_pop'] / pop_df['global_pop']
        self.pop_df = pop_df.copy()
        
        pop_cumul = self.pop_df.drop(columns=['propn','global_pop']).copy().rename(columns={'sbRgnAl':'iso'})
        pcomb = pd.DataFrame(list(itertools.product(pop_cumul.iso.unique(),p.ann_yrs)),columns=['iso','year'])
        pop_cumul = pop_cumul.merge(pcomb,how='outer').sort_values(by=['iso','year'])
        pop_cumul['total_pop'] = pop_cumul['total_pop'].interpolate(method='linear')
        pop_cumul = pop_cumul[pop_cumul.year>=2019].copy().groupby(['iso'])[['year','iso','total_pop']].apply(lambda x: x.assign(cumul_pop = x['total_pop'].cumsum())).reset_index(drop=True)
        self.pop_cumul = pop_cumul.copy()

        # gdp by country
        dfssp= pd.read_csv(f'../modules/4_health_impacts/pm25_mortality/data_inputs/SSP_data/population/pop_{p.ssp}.csv')
        dfgdp = pd.read_csv('../modules/4_health_impacts/pm25_mortality/data_inputs/SSP_data/gdp_ppp_SSP.csv')
        df_gdp = dfgdp[dfgdp.SCENARIO=='SSP2'].rename(columns={'REGION':'iso','X2100':'gdp','X2020':'gdp0'})[['COUNTRY','iso','gdp','gdp0']].copy()
        df_ssp = dfssp[dfssp.VARIABLE=='Population'].rename(columns={'REGION':'iso','X2100':'pop','X2020':'pop0'})[['COUNTRY','iso','pop','pop0']].copy()
        df_gdp = df_gdp.merge(df_ssp,on=['COUNTRY','iso'],how='left')
        df_gdp['gdppc'] = (df_gdp['gdp'] / df_gdp['pop']) * 1000
        df_gdp['gdppc0'] = (df_gdp['gdp0'] / df_gdp['pop0']) * 1000
        df_gdp['gdppc_growth'] = (df_gdp['gdppc'] / df_gdp['gdppc0'])
        self.df_gdp = df_gdp.copy()




class load_gcam_outputs():
    '''
    reads in inputs and does minor processing
    '''
    def __init__(self, scenarioParamsObj, mapperObj):
        p = scenarioParamsObj
        m = mapperObj

        # temperature
        gmst_df = pd.DataFrame()
        for scen in p.scens:
            if not 'srm' in scen:
                temp = pd.read_csv(f'{p.outpath}{scen}/{scen}_global_mean_surface_temperature.csv').drop(columns=['Units']).assign(scenario=p.scen_dict[scen])
            else:
                temp = pd.read_csv(f'{p.outpath}{scen[:-4]}/{scen[:-4]}_global_mean_surface_temperature_srm.csv').drop(columns=['Units']).assign(scenario=p.scen_dict[scen])
            gmst_df = pd.concat([gmst_df,temp])
        self.gmst_df = gmst_df

        # nonCO2 emissions
        dft = pd.DataFrame()
        for scen in p.scens:
            if not 'srm' in scen:
                df1 = pd.read_csv(f'{p.outpath}{scen}/{scen}_nonCO2_emissions_by_region.csv').assign(scenario=p.scen_dict[scen])
            else:
                df1 = pd.read_csv(f'{p.outpath}{scen[:-4]}/{scen[:-4]}_nonCO2_emissions_by_region.csv').assign(scenario=p.scen_dict[scen])
            df1 = df1[df1.ghg.isin(m.gases)].copy(deep=True)
            df1['gas'] = df1['ghg'].map(m.gas_mapper)
            df1 = df1.drop(columns=['ghg','Units','region']).groupby(['scenario','year','gas']).sum().reset_index()
            dft = pd.concat([dft, df1], ignore_index=True)
        dft = dft.merge(m.gwp_map[['gas','demand_adjust']], on='gas', how='left')
        dft['MtCO2e'] = dft['value'] * dft['demand_adjust']
        dft = dft.drop(columns=['value','demand_adjust']).groupby(['scenario','year','gas']).sum().reset_index()

        # co2 emissions
        dfco2 = pd.DataFrame()
        for scen in p.scens:
            if not 'srm' in scen:
                temp = pd.read_csv(f'{p.outpath}{scen}/{scen}_CO2_emissions_by_region.csv').drop(columns=['Units','region']).assign(scenario=p.scen_dict[scen])
            else:
                temp = pd.read_csv(f'{p.outpath}{scen[:-4]}/{scen[:-4]}_CO2_emissions_by_region.csv').drop(columns=['Units','region']).assign(scenario=p.scen_dict[scen])
            temp = temp.groupby(['scenario','year']).sum().reset_index()
            dfco2 = pd.concat([dfco2,temp])
        dfco2['MtCO2e'] = dfco2['value']*m.gwp_map[m.gwp_map.gas=='CO2']['demand_adjust'].values[0]
        dfco2['gas'] = 'CO2'
        dfco2 = dfco2[['scenario','year','gas','MtCO2e']].reset_index(drop=True)

        # LUC co2 emissions
        dflu = pd.DataFrame()
        for scen in p.scens:
            if not 'srm' in scen:
                temp = pd.read_csv(f'{p.outpath}{scen}/{scen}_LUC_emissions_by_region.csv').assign(scenario=p.scen_dict[scen])
            else:
                temp = pd.read_csv(f'{p.outpath}{scen[:-4]}/{scen[:-4]}_LUC_emissions_by_region.csv').assign(scenario=p.scen_dict[scen])
            temp = temp[['scenario','year','value']].copy().groupby(['scenario','year']).sum().reset_index()
            dflu = pd.concat([dflu,temp[['scenario','year','value']]])
        dflu['MtCO2e'] = dflu['value']*m.gwp_map[m.gwp_map.gas=='CO2_LUC']['demand_adjust'].values[0]
        dflu['gas'] = 'CO2_LUC'
        dfl = dflu[['scenario','year','gas','MtCO2e']].reset_index(drop=True)

        self.dfghg = pd.concat([dft, dfco2, dfl], ignore_index=True)
        dfco2e = self.dfghg.drop(columns=['gas']).groupby(['scenario','year']).sum().reset_index()
        dfco2e['GtCO2e'] = dfco2e['MtCO2e']/1000
        self.dfco2e = dfco2e.copy()




class load_historical_inputs():
    '''
    reads in inputs and does minor processing
    '''
    def __init__(self, scenarioParamsObj):
        p = scenarioParamsObj

        # ghg emissions (European Commission): https://zenodo.org/records/16640595 Jones et al. (2025)
        hist_ghg = pd.read_csv('./historical_obs_data/hist_ghg_jones2025.csv')
        hist_ghg = hist_ghg[hist_ghg.Year>=1975].rename(columns={'Year':'year','Annual greenhouse gas emissions including land use':'GtCO2e'})[['year','GtCO2e']].copy()
        hist_ghg['GtCO2e'] /= 1e9

        # PM2.5: Population-weighted annual average PM2.5 concentration (World Bank from GBD 2023): https://data.worldbank.org/indicator/EN.ATM.PM25.MC.M3
        # Suggested citation: Health Effects Institute. 2025. State of Global Air 2025. Available: www.stateofglobalair.org [accessed MM/DD/YYYY].
        # Data source: Global Burden of Disease Study 2023. IHME, 2025.
        hist_pm = dict(zip([1990,1991,1992,1993,1994,1995,1996,1997,1998,1999,2000,2001,2002,2003,2004,2005,
                            2006,2007,2008,2009,2010,2011,2012,2013,2014,2015,2016,2017,2018,2019,2020],
                            [39.65573848,39.35263667,39.11251792,38.93692226,38.82585394,38.78213577,38.86644941,39.08770095,39.37408831,39.65035436,39.83651638,
                            39.90957143,39.90478988,39.82918161,39.69297838,39.51041796,38.92804503,37.83043235,36.58575007,35.56801528,35.13337479,38.60723028,
                            41.10956843,43.08575658,42.42604009,42.15565051,40.97050922,38.38567724,37.63387192,34.4926076,31.32383882]))
        hist_pm = pd.DataFrame({'year':list(hist_pm.keys()), 'μgm3':list(hist_pm.values())})

        # Temperature: data from the first figure at https://climate.copernicus.eu/copernicus-2024-first-year-exceed-15degc-above-pre-industrial-level
        hist_gmst_obs = {1979: 14.01-13.8, 1980: 14.11-13.8, 1981: 14.16-13.8, 1982: 13.97-13.8, 1983: 14.16-13.8, 1984: 13.95-13.8, 1985: 13.91-13.8,
                         1986: 14.01-13.8, 1987: 14.13-13.8, 1988: 14.16-13.8, 1989: 14.06-13.8, 1990: 14.29-13.8, 1991: 14.24-13.8, 1992: 14.02-13.8,
                         1993: 14.04-13.8, 1994: 14.08-13.8, 1995: 14.25-13.8, 1996: 14.12-13.8, 1997: 14.26-13.8, 1998: 14.42-13.8, 1999: 14.18-13.8,
                         2000: 14.18-13.8, 2001: 14.32-13.8, 2002: 14.42-13.8, 2003: 14.40-13.8, 2004: 14.35-13.8, 2005: 14.48-13.8, 2006: 14.44-13.8,
                         2007: 14.43-13.8, 2008: 14.30-13.8, 2009: 14.44-13.8, 2010: 14.49-13.8, 2011: 14.40-13.8, 2012: 14.41-13.8, 2013: 14.45-13.8,
                         2014: 14.51-13.8, 2015: 14.64-13.8, 2016: 14.79-13.8, 2017: 14.71-13.8, 2018: 14.64-13.8, 2019: 14.75-13.8,
                         2020: 14.79-13.8, 2021: 14.63-13.8, 2022: 14.67-13.8, 2023: 14.97-13.8
                        }
        hist_gmst_obs = pd.DataFrame({'year':list(hist_gmst_obs.keys()), 'degC_obs':list(hist_gmst_obs.values())})
        # NOAA: Approximately 13.7C; Climate Change Tracker: Roughly 13.84C; Berkeley Earth: Estimates vary slightly, around 13.79C; GMAT is globally averaged tas.

        self.hist_df = hist_ghg.merge(hist_pm, on='year', how='outer').merge(hist_gmst_obs, on='year', how='outer')

        # hist_mort
        pmort_ch=pd.read_csv('./processed_data/mort_comparison/compare_pts_pm2p5_convexhull.csv')[['year_reported','excess_deaths']]
        self.pmort_ch = pmort_ch[(~pmort_ch.year_reported.isin([2010,2013]))].copy()
        self.tmort_ch=pd.read_csv('./processed_data/mort_comparison/compare_pts_temperature_convexhull.csv')[['year_reported','excess_deaths']]
        pmort_h=pd.read_csv('./processed_data/mort_comparison/compare_pts_pm2p5.csv')[['study','year_reported','excess_deaths','is_GBD']]
        self.pmort_h = pmort_h[(pmort_h.is_GBD==1)&(~pmort_h.study.str.contains('2005')) # that study only accounts for Cardiopulmonary & LC
                              ].sort_values(by='year_reported').copy().reset_index(drop=True)
        self.tmort_h=pd.DataFrame({'study':['Zhao et al. (2021)']*3,'year_reported':[2000, 2010, 2019],'excess_deaths':[5.137, 5.083, 4.975]}) #adding detail to Zhao results




### custom rounded axes for maps ###
class StaticColorAxisBBox(mpatches.FancyBboxPatch):
    def set_edgecolor(self, color):
        if hasattr(self, "_original_edgecolor"):
            return
        self._original_edgecolor = color
        self._set_edgecolor(color)
    def set_linewidth(self, w):
        super().set_linewidth(1)
class FancyAxes(Axes):
    name = "fancy_box_axes"
    _edgecolor: str
    def __init__(self, *args, **kwargs):
        self._edgecolor = kwargs.pop("edgecolor", None)
        super().__init__(*args, **kwargs)
    def _gen_axes_patch(self):
        return StaticColorAxisBBox((0, 0),1.0,1.0,boxstyle="round, rounding_size=0.12, pad=0",edgecolor=self._edgecolor,linewidth=3,mutation_aspect=1.76910045) #add mutation_aspect=1.76910045 for even rounding




def custom_cmap(cmap0 = plt.cm.coolwarm, num: list = [1,1,1,1], frac: list = [0.25,0.25,0.25,0.25], clr: list = [0], st: float = 0):
    '''
    custom colormap for intuitive visualization when data ranges are inconsistent.
    increments by each integer in num for each fraction of the colorbar in frac.
    (frac does not need to sum to 1, unless you want the full range of the original colormap)
    cmap0: the standard colormap to customize (can find these online)
    num: a list of integers > 0, of any length
    frac: a list of floats between 0 and 1, of any length
    one could also edit clr and st (starting color and its frac location) for more customization
    clr: single-element list with one integer, usually want this to be zero
    st: float for starting point of colormap, usually want this to be zero
    '''
    clrs, stfrac = clr, st
    for n in range(len(num)):
        clrs = clrs + [stfrac+num[n]*i for i in range(1,int(frac[n]*256/num[n])+1)]
        stfrac = stfrac + int(frac[n]*256)
    cmap1 = mpl.colors.LinearSegmentedColormap.from_list('Custom cmap', [cmap0(i) for i in clrs], 512)
    return cmap1




def truncate_colormap(cmap, minv=0.0, maxv=1.0, n=256):
    return mcolors.LinearSegmentedColormap.from_list('trunc({n},{a:.2f},{b:.2f})'.format(n=cmap.name,a=minv,b=maxv),cmap(np.linspace(minv,maxv,n)))




def get_GIS_inputs(paramObj):
    p = paramObj

    # GIS shapefiles
    countries = gpd.read_file('../modules/1_iam/gcam_shapefiles/mapCountries.shp')
    countries['sbRgnAl'] = countries['sbRgnAl'].str.replace('SDS','SSD') # aligning ISOs, should be fixed but just in case
    countries['sbRgnAl'] = countries['sbRgnAl'].str.replace('PSX','PSE')
    countries['sbRgnAl'] = countries['sbRgnAl'].str.replace('SAH','ESH')
    countries['sbRgnAl'] = countries['sbRgnAl'].str.replace('ROU','ROM')
    impact_regions = gpd.read_file('../modules/2_climate/input_data/impact_regions/fixed_ir.shp')
    # SP- and CL- have zero population, KO- is Kosovo, CA- is the Caspian Sea
    impact_regions = impact_regions[~(impact_regions.hierid.isin(['SP-','CL-']))].copy().reset_index(drop=True)
    impact_regions.iloc[impact_regions[impact_regions.ISO=='CA-'].index,3] = 'IRN'
    impact_regions.iloc[impact_regions[impact_regions.ISO=='KO-'].index,3] = 'XKX'

    p.countries = countries
    p.impact_regions = impact_regions

    return None
