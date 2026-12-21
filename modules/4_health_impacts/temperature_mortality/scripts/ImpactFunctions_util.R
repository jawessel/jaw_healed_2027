# '%&%' provided by scripts/utils.R

# Load necessary libraries for parallel processing and progress tracking
library(ncdf4)
library(lubridate)
library(future.apply)
library(progressr)

impact.func.noadapt <- function(IRs, prj, clim, incomes, incomes_baseline, MMTs, ir_temps, sim_yrs, results_dir="temp_results", adapt, focus, i_step=-1, scen){

  # Create a directory for intermediate results to enable checkpointing and resuming.
  if (!dir.exists(results_dir)) {
    dir.create(results_dir, recursive = TRUE)
  }

  # Pre-calculate variables to be used by workers.
  if(length(focus)==0){focus <- IRs}
  yrs_vector <- seq(as.Date(paste0(sim_yrs[1],"-01-01")), as.Date(paste0(tail(sim_yrs,1),"-12-31")), by = "1 day")
  yrs_vector <- year(yrs_vector[format(yrs_vector, "%m-%d") != "02-29"])

  # Use future_lapply for parallel execution over each impact region.
  # This replaces the main 'for' loop.
  future_lapply(focus, function(ir_id) {
    result_file <- file.path(results_dir, paste0(ir_id, ".rds"))
    # This check allows resuming a job without re-computing finished tasks.
    if (file.exists(result_file)) {
      message(sprintf("Skipping %s", ir_id))
      return(NULL)
    }

    # Each worker opens its own connection to the NetCDF file.
    ir_temps_worker <- nc_open(ir_temps)
    on.exit(nc_close(ir_temps_worker), add = TRUE)

    ir_index <- match(ir_id, IRs)
    idx_st <- (((sim_yrs[1]-1980)*365) + 1)  # if(sim_yrs[1]==2019){idx_st <- 14236}else if(sim_yrs[1]==2010){idx_st <- 10951}
    tas <- ncvar_get(ir_temps_worker, varid="tas", start=c(ir_index, idx_st), count=c(1, -1))
    tas <- tas - 273.15
    tas <- round(tas, 1)

    #temps.range <- seq(floor(min(tas)), ceiling(max(tas)), 0.1)
    temps.range <- seq(floor(min(c(min(tas),min(MMTs[ir_id,])))), ceiling(max(c(max(tas),max(MMTs[ir_id,])))), 0.1)
    temps.range <- round(temps.range, 1)
    betas <- calc.beta.curve.noadapt(prj, clim[ir_id], incomes_baseline[ir_id], MMTs[ir_id,], temps.range)

    impact <- impact.hot <- impact.cold <- betas[as.character(tas),]
    impact.hot[tas < MMTs[ir_id,1],1] <- 0
    impact.cold[tas > MMTs[ir_id,1],1] <- 0
    impact.hot[tas < MMTs[ir_id,2],2] <- 0
    impact.cold[tas > MMTs[ir_id,2],2] <- 0
    impact.hot[tas < MMTs[ir_id,3],3] <- 0
    impact.cold[tas > MMTs[ir_id,3],3] <- 0

    total <- apply(impact, 2, FUN=function(x){tapply(x, yrs_vector, "sum", na.rm=T)})
    heat <- apply(impact.hot, 2, FUN=function(x){tapply(x, yrs_vector, "sum", na.rm=T)})
    cold <- apply(impact.cold, 2, FUN=function(x){tapply(x, yrs_vector, "sum", na.rm=T)})

    ir_mort <- array(c(total, heat, cold), dim=c(dim(total), 3))
    dimnames(ir_mort) <- list(rownames(total), colnames(total), c("Total", "Heat", "Cold"))

    # Save the result for this single IR, enabling checkpointing.
    saveRDS(ir_mort, file = result_file)
    message(sprintf("Completed %s", ir_id))
    return(NULL)
  }, future.seed = TRUE) # future.seed ensures reproducibility of parallel random number generation.

  # --- Combine individual results into a final array ---
  message("All regions processed. Combining results...")
  Mort.annual <- array(dim=c(length(IRs), length(sim_yrs), 3, 3),
                       dimnames=list(IRs, as.character(sim_yrs), c("<5","5-64",">64"), c("Total","Heat","Cold")))

  for (ir_id in IRs) {
    result_file <- file.path(results_dir, paste0(ir_id, ".rds"))
    if (file.exists(result_file)) {
      Mort.annual[as.character(ir_id), , , ] <- readRDS(result_file)
    } else {
      warning(paste("Result file not found for IR:", ir_id))
    }
  }
  gc()
  if (as.integer(i_step)>=0){
    saveRDS(Mort.annual, file = paste0("./temp/mc/"%&%scen%&%"_2100MortRate_MonteCarlo_"%&%adapt%&%"_",i_step,".rds"))
  }
  return(Mort.annual)
}


impact.func.adapt.timevarying <- function(IRs,prj,clim,incomes,incomes_baseline,MMTs,ir_temps,sim_yrs,results_dir="temp_results",adapt,focus,i_step=-1,scen){

  if (!dir.exists(results_dir)) {
    dir.create(results_dir, recursive = TRUE)
  }

  if(length(focus)==0){focus <- IRs}

  yrs_vector <- seq(as.Date(paste0(sim_yrs[1],"-01-01")), as.Date(paste0(tail(sim_yrs,1),"-12-31")), by = "1 day")
  yrs_vector <- year(yrs_vector[format(yrs_vector, "%m-%d") != "02-29"])
  unique_sim_yrs <- unique(yrs_vector)

  future_lapply(focus, function(ir_id) {
    result_file <- file.path(results_dir, paste0(ir_id, ".rds"))
    if (file.exists(result_file)) {
      #message(sprintf("Skipping %s", ir_id))
      return(NULL)
    }

    ir_temps_worker <- nc_open(ir_temps)
    on.exit(nc_close(ir_temps_worker), add = TRUE)

    ir_index <- match(ir_id, IRs) ######
    idx_st <- (sim_yrs[1]-1980)*365 + 1   # if(sim_yrs[1]==2019){idx_st <- 14236}else if(sim_yrs[1]==2010){idx_st <- 10951}
    tas <- ncvar_get(ir_temps_worker, varid="tas", start=c(ir_index, idx_st), count=c(1, -1))
    tas <- tas - 273.15
    tas <- round(tas, 1)

    ir_mort_annual <- array(dim=c(length(unique_sim_yrs), 3, 3),
                            dimnames=list(as.character(unique_sim_yrs), c("<5","5-64",">64"), c("Total","Heat","Cold")))

    for(yr in unique_sim_yrs){
      temps.yr <- tas[yrs_vector == yr]
      if (length(temps.yr) == 0) next # Skip if no data for this year

      temps.range <- seq(floor(min(c(min(temps.yr),min(MMTs[ir_id,])))), ceiling(max(c(max(temps.yr),max(MMTs[ir_id,])))), 0.1)
      temps.range <- round(temps.range, 1)

      if(adapt%in%c("IncAdapt","FullAdapt")){ 
        betas <- calc.beta.curve.adapt(prj, clim[ir_id, as.character(yr)], incomes[ir_id, as.character(yr)], incomes_baseline[ir_id], MMTs[ir_id,], temps.range)
      }else{
        betas <- calc.beta.curve.noadapt(prj, clim[ir_id, as.character(yr)], incomes_baseline[ir_id], MMTs[ir_id,], temps.range)
      }

      impact <- impact.hot <- impact.cold <- betas[as.character(temps.yr),]
      impact.hot[temps.yr < MMTs[ir_id,1],1] <- 0
      impact.cold[temps.yr > MMTs[ir_id,1],1] <- 0
      impact.hot[temps.yr < MMTs[ir_id,2],2] <- 0
      impact.cold[temps.yr > MMTs[ir_id,2],2] <- 0
      impact.hot[temps.yr < MMTs[ir_id,3],3] <- 0
      impact.cold[temps.yr > MMTs[ir_id,3],3] <- 0

      ir_mort_annual[as.character(yr),,"Total"] <- apply(impact, 2, "sum", na.rm=T)
      ir_mort_annual[as.character(yr),,"Heat"] <- apply(impact.hot, 2, "sum", na.rm=T)
      ir_mort_annual[as.character(yr),,"Cold"] <- apply(impact.cold, 2, "sum", na.rm=T)
    }

    saveRDS(ir_mort_annual, file = result_file)
    message(sprintf("Completed %s", ir_id))
    return(NULL)
  }, future.seed = TRUE)


  message("All regions processed. Combining results...")
  Mort.annual <- array(dim=c(length(IRs), length(sim_yrs), 3, 3),
                       dimnames=list(IRs, as.character(sim_yrs), c("<5","5-64",">64"), c("Total","Heat","Cold")))
  a_count <- 0
  for (ir_id in IRs) {
    result_file <- file.path(results_dir, paste0(ir_id, ".rds"))
    if (file.exists(result_file)) {
      Mort.annual[as.character(ir_id), , , ] <- readRDS(result_file)
      a_count <- a_count + 1
    } else {
      warning(paste("Result file not found for IR:", ir_id))
    }
  }
  if (as.integer(i_step)>=0){
    saveRDS(Mort.annual, file = paste0("./temp/mc/"%&%scen%&%"_2100MortRate_MonteCarlo_"%&%adapt%&%"_",i_step,".rds"))
    if (a_count==24378) {
      unlink(results_dir, recursive = TRUE, force = TRUE)
    }
  }
  gc()
  return(Mort.annual)
}
