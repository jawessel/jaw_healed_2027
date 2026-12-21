# this step is already done and does not need to be run again unless using a fresh stitches installation.

from importlib import resources
import os
import pandas as pd
import numpy as np
from tqdm import tqdm
from sklearn.linear_model import LinearRegression
import math as math
import pyproj
proj_data_dir = os.path.join(sys.prefix, 'share', 'proj')
if os.path.exists(proj_data_dir):
    pyproj.datadir.set_data_dir(proj_data_dir)

import sys
import fsspec
import intake
import xarray as xr

# utils
def selstr(a, start, stop):
    if type(a) not in [str]:
        raise TypeError("a: must be a single string")
    out = []
    for i in range(start, stop):
        out.append(a[i])
    out = "".join(out)
    return out

def combine_df(df1, df2):
    incommon = df1.columns.intersection(df2.columns)
    if len(incommon) > 0:
        raise TypeError("a: df1 and df2 must have unique column names.")
    df1["j"] = 1
    df2["j"] = 1
    out = df1.merge(df2)
    out = out.drop(columns="j")
    return out

def check_columns(data, names):
    col_names = set(data.columns)
    if not (type(names) == set):
        raise TypeError("names must be a set.")
    if not (names.issubset(col_names)):
        raise TypeError(f'Missing columns from "{data}".')
    
def load_data_files(path):
    if not os.path.isdir(path):
        raise TypeError("subdir does not exist")
    files_to_process = [os.path.join(path, f) for f in os.listdir(path) if not '.DS_Store' in f]
    raw_data = []
    for f in files_to_process:
        extension = os.path.splitext(f)[-1].casefold()
        if extension == ".csv":
            d = pd.read_csv(f)
        elif extension == ".pkl":
            d = pd.read_pickle(f)
        else:
            d = None
        raw_data.append(d)
    raw_data = pd.concat(raw_data)
    return raw_data

def rbind(dat1, dat2):
    if dat1.shape[0] == 0:
        return dat2
    if dat2.shape[0] == 0:
        return dat1
    out = pd.concat([dat1, dat2])
    return out

def join_exclude(dat, drop):
    dat = dat.copy()
    drop = drop.copy()
    in_common = list(set(dat.columns) & set(drop.columns))  # figure out what columns are in common between the two dfs
    drop["drop"] = 1  # add an indicator column to indicate which rows need to be dropped
    out = dat.merge(drop, how="left", on=in_common)
    out = out.loc[out["drop"].isna()]  # remove the entries that need to be dropped
    out = out[dat.columns]  # select the columns
    return out

def get_lat_name(ds):
    for lat_name in ["lat", "latitude"]:
        if lat_name in ds.coords:
            return lat_name
    raise RuntimeError("Couldn't find a latitude coordinate")

def global_mean(ds):
    lat = ds[get_lat_name(ds)]
    weight = np.cos(np.deg2rad(lat))
    weight /= weight.mean()
    other_dims = set(ds.dims) - {"time"}
    return (ds * weight).mean(other_dims)

def get_ds_meta(ds):
    v = ds.variable_id
    data = [{"variable":v,"experiment":ds.experiment_id,"units":ds[v].attrs["units"],"frequency":ds.attrs["frequency"],
             "ensemble":ds.attrs["variant_label"],"model":ds.source_id}]
    df = pd.DataFrame(data)
    return df

def calculate_rolling_mean(data, size):
    # Check inputs
    check_columns(data, {"model", "experiment", "ensemble", "year", "value", "variable"})
    # Index the data frame by the year, so that the rolling mean respects the years
    data.index = data["year"]
    group_by = ["model", "experiment", "ensemble", "variable"]
    # previously, we just had a call: rslt = data.groupby(group_by)['value'].rolling(size, center=True).mean().reset_index()
    # This returns the proper rolling mean on grouped data, but the first and last (size-1)/2 values in each grouped time series return NaN
    # because the full window isn't available on both sides of the values there. We want to still have 'semi-smoothed' values there, as in,
    # we average whatever data we have in each grouped time series. So for a window size=5, the smoothed 2099 value would be the average of
    # 2097-2100 in our goal set up (as opposed to 2097-2101 if we had the full 5 years of data centered on 2099).
    # To get pd.rolling(min_periods-1) to apply to grouped data, we wrap it in `transform` and save as a new column:
    rslt = data.copy()
    rslt["rollingAvg"] = rslt.groupby(group_by)["value"].transform(lambda x: x.rolling(size, center=True, min_periods=1).mean())
    # rename so that value is the smoothed data:
    rslt = (rslt.drop(columns="value", axis=1).rename(columns={"rollingAvg": "value"}).reset_index(drop=True))
    return rslt

def chunk_ts(df, n, base_chunk=0):
    # Check inputs
    df = df.drop_duplicates().reset_index(drop=True).copy()
    check_columns(df, {"year", "variable", "value"})
    if not (len(df["variable"].unique()) == 1):
        raise TypeError(f'Multiple variables discovered in "{df}"')
    # do the offset for the staggered windows
    if base_chunk > n:
        raise TypeError("base_chunk cannot be larger than n")
    df = df[base_chunk:].copy()
    # Add a column of data that categorizes the data into the different periods, right now we allow for a list that is smaller than n at the end.
    yr_len = len(df["year"].unique())
    # Determine the number of unique n sized chunks, right now we assume that at most a chunk can have n entries or less.
    n_chunks = math.ceil(yr_len / n)
    # Make an np array of the chunk labels, where each label repeats n times.
    chunk_labels = np.repeat(list(range(0, n_chunks)), n)
    # Subset the chunk list so that matches the length of the data frame.
    chunk_labels = chunk_labels[range(0, yr_len)]
    df["chunk"] = chunk_labels
    return df

def get_chunk_info(df):
    # Check the inputs
    flag = "index" in df.columns
    if flag:
        del df["index"]
    check_columns(df, {"year", "variable", "value", "chunk"})
    if not (len(df["variable"].unique()) == 1):
        raise TypeError(f'Multiple variables discovered in "{df}"')
    # Save information that will be added to
    extra_columns = list(set(df.columns).difference({"chunk", "value", "year"}))
    extra_info = df[extra_columns].drop_duplicates()
    if not (len(extra_info) == 1):
        raise TypeError("More than one type of data being read into the function.")
    # Group the data frame by the chunk label so that we can use a for loop to extract information from each chunk of data.
    df_gby = df.groupby("chunk")
    # Use loop to work through different chunks/periods of data, gather info about each start/stop year, the central value, and rate of change.
    index = 0
    for key, chunk in df_gby:
        # Save some information about the period of data, when it starts and stops.
        chunk["year"] = chunk["year"].astype(int)
        start_yr = min(chunk["year"])
        end_yr = max(chunk["year"])
        # Get the fx, the value of the center of the time period
        x = math.ceil(np.median(chunk["year"]))  # right now we select the one from the high year
        fx = chunk[chunk["year"] == x]["value"].values[0]
        # Prepare the x and y inputs from the data frame for the linear regression.
        x_input = chunk["year"].values.reshape(-1, 1)
        y_input = chunk["value"].values.reshape(-1, 1)
        # Fit linear regression, extract slope or dx from the fit. Make sure the dx is floating value that's easily stored in a dataframe.
        model = LinearRegression()
        model.fit(x_input, y_input)
        dx = float(model.coef_[0])
        # Format the the chunk data into a pandas data frame.
        row = pd.DataFrame([[start_yr, end_yr, x, fx, dx]],columns=["start_yr", "end_yr", "year", "fx", "dx"],)
        if index == 0:
            fx_dx_info = row
            index += 1
        else:
            fx_dx_info = pd.concat([fx_dx_info, row])
    extra_info["i"] = 1
    fx_dx_info["i"] = 1
    out = pd.merge(left=extra_info, right=fx_dx_info, left_on="i", right_on="i")
    out = out.loc[:, out.columns != "i"].copy()
    data_types_dict = {"start_yr": "int32", "year": "int32", "end_yr": "int32"}
    out = out.astype(data_types_dict)
    return out

def subset_archive(staggered_archive, end_yr_vector):
    out = (staggered_archive[staggered_archive["end_yr"].isin(end_yr_vector)].reset_index(drop=True).copy())
    return out

def get_global_tas(path):
    # Computes weighted annual GMSAT from CMIP6 files on Pangeo. :param path: A Zarr store path to the CMIP6 files. :return: Path to file containing weighted GMSAT.
    temp_dir = './temp'
    if not os.path.isdir(temp_dir):
        os.mkdir(temp_dir)
    tag = path.replace("/", "_")
    file_name = str(tag.replace("gs:__", "")) + "temp.csv"
    ofile = str(temp_dir) + "/" + file_name
    if not os.path.isfile(ofile):
        # Download the CMIP data & calculate the weighted annual global mean.
        d = pangeo.fetch_nc(path)
        gl_mean = global_mean(d)
        annual_mean = gl_mean.coarsen(time=12).mean()
        # Format the CMIP meta data & global means, then combine into a single data frame.
        meta = get_ds_meta(d)
        t = annual_mean["time"].dt.strftime("%Y%m%d").values
        year = list(map(lambda x: selstr(x, start=0, stop=4), t))
        val = annual_mean["tas"].values
        d = {"year": year, "value": val}
        df = pd.DataFrame(data=d)
        out = combine_df(meta, df)
        out.to_csv(ofile, index=False)
        return ofile
    else:
        return ofile

def calculate_anomaly(data, startYr=1995, endYr=2014):
    check_columns(data, {"variable", "experiment", "ensemble", "model", "year", "value"})
    to_use = data[["model", "experiment", "ensemble", "year", "value"]].copy()
    # Calculate the average value for the reference period defined by the startYr and ednYr arguments. The default reference period is set from 1995-2014.
    # Start by subsetting the data so that it only includes values from the specified reference period.
    to_use["year"] = to_use["year"].astype(int)
    to_use = to_use[to_use["experiment"] == "historical"]
    subset_data = to_use[to_use["year"].between(startYr, endYr)]
    # Calculate the time-averaged reference value for each ensemble realization. This reference value will be used to convert from absolute to relative temperature.
    reference_values = (subset_data.groupby(["model", "ensemble"]).agg({"value": lambda x: sum(x) / len(x)}).reset_index().copy())
    reference_values = reference_values.rename(columns={"value": "ref_values"})
    # Combine the dfs that contain the absolute temperature values with the reference values. Then calculate the relative temperature.
    merged_df = data.merge(reference_values, on=["model", "ensemble"], how="inner")
    merged_df["value"] = merged_df["value"] - merged_df["ref_values"]
    merged_df = merged_df.drop(columns="ref_values")
    return merged_df

def paste_historical_data(input_data):
    #This function appends the appropriate historical data to each future scenario, ensuring that, for example, SSP585 realization 1 contains data from 1850-2100.
    #:param input_data: A DataFrame of the CMIP absolute temperature. :return: A DataFrame of the smoothed time series with a rolling mean applied.
    # Relabel the historical values so that there is a continuous rolling mean between the historical and future values.
    historical_data = input_data[input_data["experiment"] == "historical"].copy() # Subset the historical data
    fut_exps = ["ssp126","ssp245","ssp370","ssp585","ssp534-over","ssp119","ssp434","ssp460"] # Create a subset of the future data
    future_data = input_data[input_data["experiment"].isin(fut_exps)]
    future_scns = set(future_data["experiment"].unique())
    frames = []
    for scn in future_scns:
        d = historical_data.copy()
        d["experiment"] = scn
        frames.append(d)
    frames.append(future_data)
    data = pd.concat(frames)
    d = (data.groupby(["variable", "experiment", "ensemble", "model", "year"])["value"].agg("mean").reset_index())
    return d

def fetch_pangeo_table():
    url = "https://storage.googleapis.com/cmip6/pangeo-cmip6.json"
    out = intake.open_esm_datastore(url)
    return out.df

def fetch_nc(zstore: str):
    print(f"Fetching: {zstore}")
    def update_progress_bar(mapper, bar):
        keys = list(mapper.keys())
        for key in keys:
            _ = mapper[key]  # Trigger the actual read
            bar.update(1)
    mapper = fsspec.get_mapper(zstore)
    with tqdm(total=len(mapper.keys()), desc="Downloading file components: ") as bar:
        update_progress_bar(mapper, bar)
    ds = xr.open_zarr(mapper)
    ds.sortby("time")
    return ds

smoothing_window=1
chunk_window=1
add_staggered=True
anomaly_startYr=1995
anomaly_endYr=2014

# This takes several hours to run.
# mk_tas(anomaly_startYr=anomaly_startYr, anomaly_endYr=anomaly_endYr)

# These two functions run quickly.
# mk_match(smoothing_window=smoothing_window,chunk_window=chunk_window,add_staggered=add_staggered)
# mk_pangeo()

# mk_tas: This function processes CMIP6 data hosted on Pangeo to create an archive of temperature anomaly files. It calculates anomalies based on a specified reference period.
#:return: List of paths to the created tas files
df = fetch_pangeo_table()
xps = ["historical","ssp370","ssp245","ssp119","ssp434","ssp460","ssp126","ssp585","ssp534-over"]  # experiments of interest
df = df.loc[(df["experiment_id"].isin(xps)) & (df["table_id"] == "Amon")   # monthly data
                                            & (df["grid_label"] == "gn")   # we are only interested in the results returned in the native
                                            & (df["variable_id"] == "tas") # select temperature data
                                            & (df["member_id"].str.contains("p1"))] # select only the members of the p1 physics group
to_download = tqdm(df.zstore.values)
files = list(map(get_global_tas, to_download))
# Clean Up & Quality Control
raw_data = pd.concat(list(map(pd.read_csv, files)))
# 1. check the historical dates. Make sure that the historical run starts some time before 1855 & that that it runs until 2014.
his_info = (raw_data.loc[(raw_data["experiment"] == "historical")].groupby(["model", "experiment", "ensemble"])["year"].agg(["min", "max"]).reset_index())
his_info["min"] = his_info["min"].astype(int)
his_info["max"] = his_info["max"].astype(int)
start_yr = his_info[his_info["min"] > 1855].copy()
to_remove = start_yr[["model", "experiment", "ensemble"]]
end_yr = his_info[his_info["max"] < 2014].copy()
to_remove = rbind(to_remove, end_yr[["model", "experiment", "ensemble"]])
clean_d1 = join_exclude(raw_data, to_remove)
# 2. check the future dates. Make sure that the future scenarios start at 2015 & run beyond 2098.
fut_exps = ["ssp245","ssp126","ssp585","ssp119","ssp370","ssp434","ssp534-over","ssp460"]
fut_info = (clean_d1.loc[(clean_d1["experiment"].isin(fut_exps))].groupby(["model", "experiment", "ensemble"])["year"].agg(["min", "max"]).reset_index())
fut_info["min"] = fut_info["min"].astype(int)
fut_info["max"] = fut_info["max"].astype(int)
start_yr = fut_info[fut_info["min"] > 2015].copy()
to_remove = start_yr[["model", "experiment", "ensemble"]]
end_yr = fut_info[fut_info["max"] < 2098].copy()
to_remove = rbind(to_remove, end_yr[["model", "experiment", "ensemble"]])
clean_d2 = join_exclude(clean_d1, to_remove)
# 3. Make sure that there is data from the historical experiment for each ensemble member with future results.
exp_en_mod = clean_d2[["experiment", "ensemble", "model"]].drop_duplicates().copy()
# Separate the data frame of the experiment / ensemble / model information into the historical and non historical experiments.
hist_ensemble = (exp_en_mod.loc[exp_en_mod["experiment"] == "historical"][["model", "ensemble"]].drop_duplicates().copy())
non_hist_ensemble = (exp_en_mod[exp_en_mod["experiment"] != "historical"][["model", "ensemble"]].drop_duplicates().copy())
# use an inner join to select the historical ensemble that have future results as well as the future results have have historical results.
to_keep = non_hist_ensemble.merge(hist_ensemble, how="inner", on=["ensemble", "model"])
# Update the raw data table to only include the model / ensembles members that have both a historical and non historical ensemble realization.
clean_d3 = clean_d2.merge(to_keep, how="inner")
# 4. make sure there are no missing dates.
yrs = (clean_d2.groupby(["model", "experiment", "ensemble"])["year"].agg(["min", "max", "count"]).reset_index())
yrs["min"] = yrs["min"].astype(int)
yrs["max"] = yrs["max"].astype(int)
yrs["count"] = yrs["count"].astype(int)
yrs["diff"] = (yrs["max"] - yrs["min"]) + 1
yrs["diff"] = yrs["diff"].astype(int)
to_remove = yrs[yrs["diff"] != yrs["count"]]
clean_d4 = join_exclude(clean_d3, to_remove).copy()
# Order the data frame to make sure that all of the years are in order.
cleaned_data = (clean_d4.sort_values(by=["variable", "experiment", "ensemble", "model", "year"]).reset_index(drop=True)).copy()
# Format Data- convert from absolute value to an anomaly & concatenate the historical data with the future scenarios.
data_anomaly = calculate_anomaly(cleaned_data, startYr=anomaly_startYr, endYr=anomaly_endYr).copy()
data = paste_historical_data(data_anomaly)
data = data.sort_values(by=["variable", "experiment", "ensemble", "model", "year"])
data = data[["variable", "experiment", "ensemble", "model", "year", "value"]].reset_index(drop=True)
# Add the z store values to the data frame. Get the pangeo table of contents & assert that the data frame exists and contains information.
df = fetch_pangeo_table()
df = df.loc[(df["table_id"] == "Amon") & (df["grid_label"] == "gn") & (df["variable_id"] == "tas") & (df["member_id"].str.contains("p1"))].copy()
if len(df) <= 0:
    raise Exception("Unable to connect to pangeo, make sure to disconnect from VP")
# Format the pangeo data frame so that it reflects the contents of data.
pangeo_df = df[["source_id", "experiment_id", "member_id", "variable_id", "zstore"]].drop_duplicates()
pangeo_df = pangeo_df.rename(columns={"source_id": "model","experiment_id": "experiment","member_id": "ensemble","variable_id": "variable"})
# Add the zstore file information to the data frame via a left join.
data = data.merge(pangeo_df, on=["variable", "experiment", "ensemble", "model"], how="inner")
# Modify the zstore path names to replace the future scn string with historical.
new_zstore = []
for i in data.index:
    row = data.loc[i] # Select the row from the data frame.
    fut_exps = {"ssp119","ssp126","ssp245","ssp370","ssp434","ssp460","ssp534-over","ssp585"}
    change = row["experiment"] in fut_exps
    if change:
        new = row["zstore"].replace(row["experiment"], "historical")
    else:
        new = row["zstore"]
    new_zstore.append(new)
data["zstore"] = new_zstore
# Save a copy of the tas values- will be used to get the tas data chunks. This file must be compressed so read in using pickle_utils.load()
files = []
tas_data_dir = "../package_files/stitches/data/tas-data"
for name, group in data.groupby(["model"]):
    path = str(tas_data_dir) + "/" + str(name) + "_tas.csv"
    files.append(path)
    group.to_csv(path, index=False)
print("Global tas data complete")
return files

# mk_match()

# Create an archive of rate of change (dx) and mean (fx) values.:return: The file location of the matching archive.
raw_data = load_data_files("../package_files/stitches/data/tas-data")
raw_data = raw_data[raw_data["year"] <= 2100].copy()
# Smooth the anomalies, get the running mean of each time series. Each year in the original time series is retained, and the running mean recorded for each year is the mean centered on that year across smoothing_window number of years.
smoothed_data = prep.calculate_rolling_mean(raw_data, smoothing_window)
# For each group in the data set go through, chunk and extract the fx and dx values. For now we have to do this with a for loop, to process each model/experiment/ensemble/variablemindividually.
data = smoothed_data[["model", "experiment", "ensemble", "year", "variable", "value", "unit"]]
data = data.reset_index(drop=True).copy()
group_by = ["model", "experiment", "ensemble", "variable", "unit"]
out = []
for key, d in data.groupby(group_by):
    dat = d.reset_index(drop=True).copy()
    # if dataset doesn't have at least chunk_window years, print message and don't process into chunks. (doesn't make sense to create 9 year chunk window from 6 years of data, and causes issues when adding the staggered)
    if dat["year"].nunique() < chunk_window:
        mod = dat.model.unique()[0]
        exp = dat.experiment.unique()[0]
        ens = dat.ensemble.unique()[0]
        print(mod + "  " + exp + "  " + ens + "  has fewer than chunk_window=" + str(chunk_window) + " years in its time series. Skipping")
    else:
        dd = chunk_ts(df=dat, n=chunk_window)
        rslt = get_chunk_info(dd)
        rslt["unit"] = (np.repeat(d["unit"].unique(), len(rslt))).copy()
        out.append(rslt)

if add_staggered:
    # for each offset, do the prep and append.
    for offset in range(1, chunk_window):
        for key, d in data.groupby(group_by):
            dat = d.reset_index(drop=True).copy()
            # if this data set doesn't have at least chunk_window worth of years, just print a message that it isn't getting processed into chunks.
            if dat["year"].nunique() < chunk_window:
                mod = dat.model.unique()[0]
                exp = dat.experiment.unique()[0]
                ens = dat.ensemble.unique()[0]
                print(mod + "  " + exp + "  " + ens + "  has fewer than chunk_window=" + str(chunk_window) + " years in its time series. Skipping")
            else:
                dd = chunk_ts(df=dat, n=chunk_window, base_chunk=offset)
                rslt = get_chunk_info(dd)
                rslt["unit"] = (np.repeat(d["unit"].unique(), len(rslt))).copy()
                out.append(rslt)

data = pd.concat(out).reset_index(drop=True)
outdir_path = "../package_files/stitches/data/"
if add_staggered:
    ofile = str(outdir_path) + "/matching_archive_staggered.csv"
    # for the staggered archive, because we've added so many points to the archive, we keep only the points based on chunk_window years of data (basically cutting out head and tail points, which we can afford to lose).
    # This way, we don't have to change any of our stitching functions to handle those cases when we use the staggered archive
    data = data[(data["end_yr"] - data["start_yr"] + 1 == chunk_window)].copy()
    data.to_csv(ofile, index=False)
else:
    ofile = str(outdir_path) + "/matching_archive.csv"
    data.to_csv(ofile, index=False)

# mk_pangeo()

# Create copy of Pangeo files with entries in matching archive. Used in stitching to ensure only relevant Pangeo files are considered. Writes file to package data directory. :return: None
# Using the information about what experiment/ensemble/models available for matching.
archive_path = "../package_files/stitches/data/matching_archive.csv"
tas_exp_model = (pd.read_csv(archive_path)[["experiment", "ensemble", "model"]].drop_duplicates().reset_index(drop=True))
# For the future experiments make sure we add in the historical experiment info.
fut_exps = ["ssp126", "ssp245", "ssp370", "ssp585", "ssp534-over"]
hist_info = tas_exp_model.loc[tas_exp_model["experiment"].isin(fut_exps)].copy()[["model", "ensemble"]]
hist_info["experiment"] = "historical"
hist_info = hist_info.drop_duplicates()
to_keep = pd.concat([tas_exp_model, hist_info], axis=0)
to_keep = to_keep.reset_index(drop=True)
# Get the complete data table from pangeo
dat = fetch_pangeo_table()
pangeo_table = dat.loc[dat["grid_label"] == "gn"][["source_id", "experiment_id", "member_id", "variable_id", "zstore", "table_id"]].copy()
pangeo_table = pangeo_table.rename(columns={"source_id": "model", "experiment_id": "experiment", "member_id": "ensemble", "variable_id": "variable", "zstore": "zstore", "table_id": "domain"})
pangeo_table = pangeo_table.reset_index(drop=True)
# Subset the pangeo table so that it only contains information for what we have deemed as good data.
final_pangeo_table = pangeo_table.merge(to_keep, how="inner", on=["model", "experiment", "ensemble"])
# Write the file out
out_file = "../package_files/stitches/data/pangeo_table.csv"
final_pangeo_table.to_csv(out_file, index=False)