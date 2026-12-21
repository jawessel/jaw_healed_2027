
# Load packages quietly
suppressPackageStartupMessages({
  library(doSNOW)
  library(ncdf4)
  library(pracma)
  library(lubridate)
  library(tidync)
})

source("utils.R")

# temperature-mortality relationships
temp_mort_coeff <- "../../data_inputs/temperature_impacts_data/impact_regions/Agespec_interaction_response_coeff.txt"
temp_mort_covar <- "../../data_inputs/temperature_impacts_data/impact_regions/Agespec_interaction_response_covar.txt"

RunProjections_MonteCarlo <- function(mdl,SSP,adapt,scen,taspath,nsim=1000,ncpu=1,i_step){
  library(MASS)
  
  ssp_pop_gdp <- "../../data_inputs/temperature_impacts_data/impact_regions/"%&%SSP%&%"_pop_gdp_by_IR.nc4"
  
  # simulated temperatures by impact region (ba = bias-adjusted)
  annual_temps <- "/scratch/gpfs/WEIPENG/Jacob_Wessel/stitch/scenarios/"%&%taspath%&%"/bias_adjusted/ir_agg/bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_ann_"%&%scen%&%".nc"
  daily_temps <- "/scratch/gpfs/WEIPENG/Jacob_Wessel/stitch/scenarios/"%&%taspath%&%"/bias_adjusted/ir_agg/bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_"%&%scen%&%".nc"
  
  source("CalculateBetasFunctions_util.R")
  source("ImpactFunctions_util.R")
  
  # Step 1 - Set coefficients and load MMTs
  
  # Read in coefficients
  coeff.b <- read.delim(temp_mort_coeff)[,2:37]
  coeff.b <- as.numeric(coeff.b[1,])
  
  # Read in var-cov matrix
  coeff.vcv <- read.delim(temp_mort_covar)[1:36,2:37]
  coeff.vcv <- as.matrix(coeff.vcv)
  
  # Load MMTs (already in Celsius)
  mmt_by_ir <- "../../temperature_impacts/calculated_MMTs/MMTs_"%&%mdl%&%"_"%&%SSP%&%"_"%&%scen%&%"_bapgf_dens_wt_gdpfix2k19.rds"
  MMTs <- readRDS(file=mmt_by_ir)

  # Generate nsim sample coefficients using multivariate normal
  set.seed(12345)
  prj.b <- mvrnorm(n=nsim, mu=coeff.b, Sigma=coeff.vcv)
  prj.b <- t(prj.b)
  prj.b <- prj.b[, as.integer(i_step)]

  # Step 2 - Load incomes / SSP data
  nc <- nc_open(ssp_pop_gdp)
  gdppc <- ncvar_get(nc,"gdppc")
  dimnames(gdppc) <- list(nc$dim$year$vals,nc$dim$region$vals,nc$dim$model$vals)
  
  # Create income variable (use 13-year lag bartlett kernel for 2019)
  loggdppc <- apply(log(gdppc[,,"low"]),1,FUN=function(x){movavg(x,13,"w")})
  dimnames(loggdppc) <- list(nc$dim$region$vals,nc$dim$year$vals)

  incomes_baseline <- loggdppc[dimnames(loggdppc)[[1]],"2019"]
  
  if(adapt%in%c("IncAdapt","FullAdapt")){incomes <- loggdppc
  }else{incomes <- incomes_baseline}
  
  # load annual temperature data by impact region (IR), convert to matrix
  ann_temps <- nc_open(file=annual_temps)
  yr_temp <- ncvar_get(ann_temps,"tas")
  clim_yrs <- ann_temps$dim$year$vals
  sim_yrs <- 2100:2100
  dimnames(yr_temp) <- list(ncvar_get(ann_temps,"hierid"), clim_yrs)
  
  # Calculate 30 year lag Bartlett Kernel
  clim_kern <- t(apply(yr_temp,1,FUN=function(x){movavg(x,30,"w")}))
  dimnames(clim_kern) <- list(dimnames(clim_kern)[[1]],dimnames(yr_temp)[[2]])
  clim_kern <- clim_kern - 273.15
  
  # Load climate
  if(adapt == "NoAdapt"){
    clim_temps <- clim_kern[dimnames(clim_kern)[[1]],"2019"]
  }else if(adapt == "IncAdapt"){
    clim_temps <- array(clim_kern[dimnames(clim_kern)[[1]],"2019"],dim=c(length(dimnames(clim_kern)[[1]]),length(sim_yrs)),dimnames=list(dimnames(clim_kern)[[1]],sim_yrs))
  }else{
    clim_temps <- array(clim_kern[dimnames(clim_kern)[[1]],as.character(sim_yrs),drop=FALSE],dim=c(length(dimnames(clim_kern)[[1]]),length(sim_yrs)),dimnames=list(dimnames(clim_kern)[[1]],sim_yrs))
  }
  print("Inputs Prepped. Running Projections")
  
  # Step 4 - Run Projections
  
  # Set appropriate projection function
  if(adapt%in%c("NoAdapt")){impact.func <- impact.func.noadapt
  }else if(adapt%in%c("IncAdapt","FullAdapt","ClimAdapt")){impact.func <- impact.func.adapt.timevarying
  }else if(adapt%in%c("climtaseffect")){impact.func <- impact.func.climtaseffect}
  
  resdir <- paste0("./temp/temp_mc_results_gdpfix_"%&%scen%&%"_"%&%adapt%&%"_"%&%mdl%&%"_",i_step)
  ir_set <- dimnames(clim_kern)[[1]]
  
  Mort.rate <- impact.func(ir_set,prj.b,clim_temps,incomes,incomes_baseline,MMTs,daily_temps,sim_yrs,resdir,adapt,i_step, scen)
  dimnames(Mort.rate) <- list(ir_set,as.character(sim_yrs),c("<5","5-64",">64"),c("Total","Heat","Cold"))
  saveRDS(Mort.rate, file=paste0("./temp/"%&%scen%&%"_2100MortRate_MonteCarlo_"%&%adapt%&%"_gdpfix_",i_step,".rds"))
  print("Monte Carlo projections done and saved")
  gc()
}


if (interactive()) {
  prj <- coeff.b
  clim <- clim_temps
}

# If run non-interactively (Rscript), parse args and execute
if (!interactive()) {
  cli_args <- commandArgs(trailingOnly = TRUE)
  opts <- parse_key_value_args(cli_args)
  
  message(paste(opts$mdl, opts$SSP, opts$adapt, opts$scen, sep = ", "))
  
  RunProjections_MonteCarlo(
    scen = opts$scen,
    mdl = opts$mdl,
    SSP = opts$SSP,
    adapt = opts$adapt,
    taspath = opts$taspath,
    i=opts$i
  )
  
}


