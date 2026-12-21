import tomlkit
import sys
import os


gcam_scenario = sys.argv[1]
inpath = f"../../../intermediate_model_outputs/3_air_quality/emissions_downscaling/module-C/formatted_{gcam_scenario}_mtfr/"
years = os.listdir(inpath)

inmap_outpath = f"../../../intermediate_model_outputs/3_air_quality/global_InMAP/output/{gcam_scenario}_mtfr/"
os.makedirs(inmap_outpath, exist_ok=True)

config_outpath = f"../3_global_InMAP/config_files/{gcam_scenario}_mtfr/"
os.makedirs(config_outpath, exist_ok=True)

template_file = "default_2016CEDS_config_template.toml"

for yr in years:
    
    with open(template_file, "r", encoding="utf-8") as f:
        config_data = tomlkit.parse(f.read())

    config_data['OutputFile'] = f"{inmap_outpath}{gcam_scenario}_{yr}_inmap_output_004x003.shp"

    config_data['aep']['InventoryConfig']['COARDSYear'] = int(yr)

    config_data['aep']['InventoryConfig']['COARDSFiles']['00agr00000'] = f"{inpath}{yr}/ceds_agr.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['ene'] = f"{inpath}{yr}/ceds_ene.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['00ind00000'] = f"{inpath}{yr}/ceds_ind.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['00rco00000'] = f"{inpath}{yr}/ceds_rco.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['shp'] = f"{inpath}{yr}/ceds_shp.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['00slv00000'] = f"{inpath}{yr}/ceds_slv.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['00tra00000'] = f"{inpath}{yr}/ceds_tra.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['00wst00000'] = f"{inpath}{yr}/ceds_wst.nc"
    config_data['aep']['InventoryConfig']['COARDSFiles']['bioburn'] = f"{inpath}{yr}/bioburn.nc"

    with open(f"{config_outpath}{gcam_scenario}_{yr}_config.toml", "w", encoding="utf-8") as f:
        f.write(tomlkit.dumps(config_data))
















