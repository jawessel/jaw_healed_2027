#############
# Code to calculate minimum mortality temperatures
# Output is a minimum mortality temperature for each age group-region pair
#############

# Load packages
library(ncdf4)
library(lubridate)
library(pracma)

# Set working directory
tas_path <- "../../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/daily/"
tas_path_annual <- "../../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/annual/"

source("utils.R")

#########################################################################################
# Step 0 - Set input parameters
#########################################################################################

if (!interactive()) {
  cli_args <- commandArgs(trailingOnly = TRUE)
  opts <- parse_key_value_args(cli_args)
  scen <- opts$scen
  mdl <- opts$mdl
  SSP <- opts$SSP
}else{
  # set manually if run interactively
  # Climate model
  mdl <- "CESM2-WACCM"
  # GDP and population data)
  SSP <- "SSP2"
  # scenario
  scen <- "reference"
}

# temperature-mortality relationships
prj.b <- read.delim("../data_inputs/Agespec_interaction_response_coeff.txt")[,2:37]
prj.b <- as.numeric(prj.b[1,])

# paths

# PGF pop density-weighted bias-adjusted
annual_temps <- ""%&%tas_path_annual%&%"bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_ann_"%&%scen%&%".nc"
daily_temps <- ""%&%tas_path%&%"bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_"%&%scen%&%".nc"

ssp_pop_gdp <- "../../../2_climate/input_data/SSP2_pop_gdp_by_IR.nc4"

# Load Climate Data

# load daily simulated temperature data by impact region (IR), convert to matrix
ir_temps <- nc_open(daily_temps)
IRs <- ncvar_get(ir_temps, "hierid")

# load annual temperature data by impact region (IR), convert to matrix
ann_temps <- nc_open(file=annual_temps)
yr_temp <- ncvar_get(ann_temps,"tas")
clim_yrs <- ann_temps$dim$year$vals
dimnames(yr_temp) <- list(ncvar_get(ann_temps,"hierid"), clim_yrs)

# Calculate 30 year lag Bartlett Kernel, implemented through movavg() with type=='w'
clim_kern = t(apply(yr_temp,1,FUN=function(x){movavg(x,30,"w")}))
dimnames(clim_kern) <- list(dimnames(clim_kern)[[1]],dimnames(yr_temp)[[2]])
clim_kern <- clim_kern - 273.15

# Load climate
clim_temps <- clim_kern[dimnames(clim_kern)[[1]],"2019"]

# Load SSP data
nc <- nc_open(ssp_pop_gdp)
gdppc <- ncvar_get(nc,"gdppc")
dimnames(gdppc) <- list(nc$dim$year$vals,nc$dim$region$vals,nc$dim$model$vals)

# Create income variable (use 13-year lag bartlett kernel for 2019, implemented through movavg() with type=='w')
loggdppc <- apply(log(gdppc[,,"low"]),1,FUN=function(x){movavg(x,13,"w")})
dimnames(loggdppc) <- list(nc$dim$region$vals,nc$dim$year$vals)
benchmarkGDPs <- loggdppc[dimnames(loggdppc)[[1]],"2019"]


# Calculate MMT
    
# Set range of temperatures to get betas for range in which MMT can fall
temps <- seq(10,30,0.1)
# Create arrays to store betas and MMTs
betas <- array(dim=c(24378,3,length(temps)))
dimnames(betas) <- list(IRs,c("0to4","5to64","65plus"),as.character(temps))

MMTs <- array(dim=c(24378,3))
ones <- array(1,dim=c(24378))

# Calculate initial betas
for(a in c(1:3)){
  print(a)
  betas[,a,] <- outer(prj.b[a]*ones,temps,"*") + outer(prj.b[12+a]*benchmarkGDPs,temps,"*") + outer(prj.b[24+a]*clim_temps,temps,"*") +
    outer(prj.b[3+a]*ones,temps^2,"*") + outer(prj.b[15+a]*benchmarkGDPs,temps^2,"*") + outer(prj.b[27+a]*clim_temps,temps^2,"*") +
    outer(prj.b[6+a]*ones,temps^3,"*") + outer(prj.b[18+a]*benchmarkGDPs,temps^3,"*") + outer(prj.b[30+a]*clim_temps,temps^3,"*") +
    outer(prj.b[9+a]*ones,temps^4,"*") + outer(prj.b[21+a]*benchmarkGDPs,temps^4,"*") + outer(prj.b[33+a]*clim_temps,temps^4,"*")
  
  MMTs[,a] <- round(temps[apply(betas[,a,],1,which.min)],1)
}

dimnames(MMTs) <- list(IRs,c("0to4","5to64","65plus"))

# Save MMTs

# PGF pop density-weighted bias-adjusted
saveRDS(MMTs,file="../outputs/calculated_MMTs/MMTs_"%&%mdl%&%"_"%&%SSP%&%"_"%&%scen%&%"_bapgf_dens_wt_gdpfix2k19.rds")
