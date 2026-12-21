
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
temp_mort_coeff <- "../data_inputs/Agespec_interaction_response_coeff.txt"
temp_mort_covar <- "../data_inputs/Agespec_interaction_response_covar.txt"

# outcome: Death Per 100,000 [100,000 * death/population]
# csvv file contains latex output in xlsx format.

RunProjections_Single <- function(mdl,SSP,adapt,scen){

  ssp_pop_gdp <- "../../../2_climate/input_data/"%&%SSP%&%"_pop_gdp_by_IR.nc4"
  
  # simulated temperatures by impact region (ba = bias-adjusted)
  annual_temps <- "../../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/annual/bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_ann_"%&%scen%&%".nc"
  daily_temps <- "../../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/daily/bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_"%&%scen%&%".nc"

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
  mmt_by_ir <- "../outputs/calculated_MMTs/MMTs_"%&%mdl%&%"_"%&%SSP%&%"_"%&%scen%&%"_bapgf_dens_wt_gdpfix2k19.rds"
  MMTs <- readRDS(file=mmt_by_ir)
  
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
  sim_yrs <- 2019:2100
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
    clim_temps <- array(clim_kern[dimnames(clim_kern)[[1]],as.character(sim_yrs)],dim=c(length(dimnames(clim_kern)[[1]]),length(sim_yrs)),dimnames=list(dimnames(clim_kern)[[1]],sim_yrs))
  }
    print("Inputs Prepped. Running Projections")
  
  # Step 4 - Run Projections
  
  # Set appropriate projection function
  if(adapt%in%c("NoAdapt")){impact.func <- impact.func.noadapt
  }else if(adapt%in%c("IncAdapt","FullAdapt","ClimAdapt")){impact.func <- impact.func.adapt.timevarying
    }else if(adapt%in%c("climtaseffect")){impact.func <- impact.func.climtaseffect}
  
  # Run projections and save output
  Mort.rate <- impact.func(dimnames(clim_kern)[[1]],coeff.b,clim_temps,incomes,incomes_baseline,MMTs,daily_temps,sim_yrs,results_dir="./temp/temp_results_"%&%scen%&%"_"%&%adapt%&%"_"%&%mdl%&%"",adapt)
  dimnames(Mort.rate) <- list(dimnames(clim_kern)[[1]],as.character(sim_yrs),c("<5","5-64",">64"),c("Total","Heat","Cold"))
  saveRDS(Mort.rate,file="../outputs/IR_mortrate/"%&%scen%&%"_MortRate_"%&%mdl%&%"_"%&%SSP%&%"_"%&%adapt%&%".rds")
  print("Projections done and saved")
}



RunProjections_MonteCarlo <- function(mdl,SSP,adapt,scen,nsim=1000,ncpu,start_num=1){
  library(MASS)
  
  ssp_pop_gdp <- "../../data_inputs/temperature_impacts_data/impact_regions/"%&%SSP%&%"_pop_gdp_by_IR.nc4"
  
  # simulated temperatures by impact region (ba = bias-adjusted)
  annual_temps <- "../../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/annual/bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_ann_"%&%scen%&%".nc"
  daily_temps <- "../../../../intermediate_model_outputs/2_climate/tas_output_data/3_aggregated/daily/bapgf_dens_wt_ir_agg_stitched_"%&%mdl%&%"_tas_"%&%scen%&%".nc"
  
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
  mmt_by_ir <- "../outputs/calculated_MMTs/MMTs_"%&%mdl%&%"_"%&%SSP%&%"_"%&%scen%&%"_bapgf_dens_wt_gdpfix2k19.rds"
  MMTs <- readRDS(file=mmt_by_ir)

  # Generate nsim sample coefficients using multivariate normal
  set.seed(12345)
  prj.b <- mvrnorm(n=nsim, mu=coeff.b, Sigma=coeff.vcv)
  prj.b <- t(prj.b)
  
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
  
  resdir <- "./temp/temp_mc_results_"%&%scen%&%"_"%&%adapt%&%"_"%&%mdl%&%""
  ir_set <- dimnames(clim_kern)[[1]]
  
  # Initialize array to store results
  Mort.rate <- array(dim=c(length(ir_set),length(sim_yrs),3,3,nsim))
  dimnames(Mort.rate) <- list(ir_set,as.character(sim_yrs),c("<5","5-64",">64"),c("Total","Heat","Cold"),as.character(c(1:nsim)))

  # Spin up parallel
  library(doSNOW)
  cl <- makeCluster(as.integer(ncpu))
  registerDoSNOW(cl)
  # Initialize cluster and load required code/packages once per worker
  clusterEvalQ(cl, { library(pracma); library(ncdf4); library(lubridate); source("CalculateBetasFunctions_util.R"); source("ImpactFunctions_util.R"); source("utils.R") })
  # Run no adaptation scenario
  pb <- txtProgressBar(max = nsim, style = 3)
  progress <- function(j) setTxtProgressBar(pb, j)
  opts <- list(progress = progress)

  # Run projections in parallel; avoid sourcing inside each iteration
  Mort.rate.temp <- foreach(i = seq.int(as.integer(start_num),nsim), .combine = 'c', .options.snow = opts,
                            .export = c('ir_set','prj.b','impact.func','clim_temps','incomes','incomes_baseline','MMTs','daily_temps','sim_yrs','resdir','adapt','scen'),
                            .packages = c('pracma','ncdf4','lubridate')) %dopar% {
    do.call(impact.func, list(ir_set,prj.b[, i],clim_temps,incomes,incomes_baseline,MMTs,daily_temps,sim_yrs,paste0(resdir,"_",i),adapt,i,scen))
  }
  stopCluster(cl)

  Mort.rate.temp <- array(Mort.rate.temp,dim=c(length(IRs),length(sim_yrs),3,3,nsim))
  dimnames(Mort.rate.temp) <- list(ir_set,c("<5","5-64",">64"),c("Total","Heat","Cold"),as.character(c(1:nsim)))

  Mort.rate[,,,as.character(c(1:nsim))] <- Mort.rate.temp

  print(en)
  saveRDS(Mort.rate,file="./temp/mc/"%&%scen%&%"_2100MortRate_MonteCarlo_"%&%mdl%&%"_"%&%SSP%&%"_"%&%adapt%&%".rds")

  print("Projections done and saved")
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
  
  message(paste(opts$mdl, opts$SSP, opts$adapt, opts$scen, opts$runstyle, sep = ", "))
  
  if (opts$runstyle=="single") {
    RunProjections_Single(
      scen = opts$scen,
      mdl = opts$mdl,
      SSP = opts$SSP,
      adapt = opts$adapt
    )
  }else if (opts$runstyle=="mc") {
    RunProjections_MonteCarlo(
      scen = opts$scen,
      mdl = opts$mdl,
      SSP = opts$SSP,
      adapt = opts$adapt,
      ncpu = opts$ncpu,
      start_num = opts$x
    )
  }
  
}


