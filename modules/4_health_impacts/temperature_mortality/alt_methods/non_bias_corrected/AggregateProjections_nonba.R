########################
# Single Run Aggregation
########################

AggregateProjections_Single <- function(mdl,SSP,adapt,scen){
  # Load packages
  library(sf)
  library(ncdf4)
  library(dplyr)
  source("utils.R")
  # '%&%' provided by utils.R
  
  # Load impact regions
  regions <- st_read("../../../../2_climate/input_data/impact_regions/fixed_ir.shp")
  regions.df <- st_drop_geometry(regions)
  
  nyr <- 82 #for 2019-2100. nyr=91 for 2010-2100
  pop_start_yr <- 92 - nyr # pop starts in 2010
  
  # outpath for mortality csv's
  outdir <- "./IR_mortrate/"
  
  # Load SSP Population data
  nc <- nc_open("../../../../2_climate/input_data/"%&%SSP%&%"_pop_gdp_by_IR.nc4")
  region_names <- nc$dim$region$vals
  pop0to4 <- ncvar_get(nc, "pop0to4", start=c(pop_start_yr, 1, 1), count=c(-1, -1, -1))
  pop5to64 <- ncvar_get(nc, "pop5to64", start=c(pop_start_yr, 1, 1), count=c(-1, -1, -1))
  pop65plus <- ncvar_get(nc, "pop65plus", start=c(pop_start_yr, 1, 1), count=c(-1, -1, -1))
  pop <- ncvar_get(nc,"pop", start=c(pop_start_yr, 1, 1), count=c(-1, -1, -1))
  dimnames(pop0to4) <- dimnames(pop5to64) <- dimnames(pop65plus) <- dimnames(pop) <- list(nc$dim$year$vals[pop_start_yr:length(nc$dim$year$vals)],region_names,nc$dim$model$vals)
  nc_close(nc)
  
  # Create regional population weights variable
  pweights0to4.regional <- array(t(pop0to4[,region_names,"low"]/pop[,region_names,"low"]),dim=c(24378,nyr,3))
  pweights5to64.regional <- array(t(pop5to64[,region_names,"low"]/pop[,region_names,"low"]),dim=c(24378,nyr,3))
  pweights65plus.regional <- array(t(pop65plus[,region_names,"low"]/pop[,region_names,"low"]),dim=c(24378,nyr,3))
  
  pweights.regional <- array(dim=c(24378,nyr,3,3))
  pweights.regional[,,1,] <- pweights0to4.regional
  pweights.regional[,,2,] <- pweights5to64.regional
  pweights.regional[,,3,] <- pweights65plus.regional
  
  rm(pweights0to4.regional,pweights5to64.regional,pweights65plus.regional)
  gc()
  
  # Create global population weights variable
  pweights0to4.global <- array(t(pop0to4[,region_names,"low"]/array(apply(pop[,,"low"],1,sum,na.rm=T),dim=c(nyr,24378))),dim=c(24378,nyr,3))
  pweights5to64.global <- array(t(pop5to64[,region_names,"low"]/array(apply(pop[,,"low"],1,sum,na.rm=T),dim=c(nyr,24378))),dim=c(24378,nyr,3))
  pweights65plus.global <- array(t(pop65plus[,region_names,"low"]/array(apply(pop[,,"low"],1,sum,na.rm=T),dim=c(nyr,24378))),dim=c(24378,nyr,3))
  
  pweights.global <- array(dim=c(24378,nyr,3,3))
  pweights.global[,,1,] <- pweights0to4.global
  pweights.global[,,2,] <- pweights5to64.global
  pweights.global[,,3,] <- pweights65plus.global
  
  rm(pweights0to4.global,pweights5to64.global,pweights65plus.global)
  gc()
  
  dimnames(pweights.regional) <- dimnames(pweights.global) <- list(dimnames(pop)[[2]],dimnames(pop)[[1]],c("<5","5-64",">64"))
  
  # Load projection results
  Mort.rate <- readRDS(file=paste0(outdir,""%&%scen%&%"_MortRate_"%&%mdl%&%"_"%&%SSP%&%"_"%&%adapt%&%"_nonba.rds"))
  Mort.rate <- Mort.rate[match(region_names,rownames(Mort.rate)),,,, drop=FALSE]
  
  # Multiply by regional weights and aggregate
  Mort.rate.regional <- apply(Mort.rate*pweights.regional,c(1,2,4),sum,na.rm=T)
  
  # Multiply by global weights and aggregate
  Mort.rate.global <- apply(Mort.rate*pweights.global,c(2,4),sum,na.rm=T)

  colnames(Mort.rate.global) <- c(""%&%scen%&%"_"%&%adapt%&%"","hot","cold")
  mort_rate_arr <- cbind(Mort.rate.global)
  mort_arr <- Mort.rate.global * rowSums(pop[,,"low"]) / 100000
  mort_arr <- setNames(as.data.frame(cbind(mort_arr, mort_rate_arr)), c('total_mort','hot','cold','total_rate','hot_rate','cold_rate'))
  
  write.csv(mort_arr,file=paste0(outdir,""%&%scen%&%"_"%&%adapt%&%"_"%&%SSP%&%"_"%&%mdl%&%"_nonba_global_mort.csv"))

  # regional summaries (larger csv)
  country_codes <- unlist(lapply(strsplit(region_names, split=".", fixed=TRUE), '[[', 1))
  iso_dict <- setNames(as.list(country_codes), region_names)

  pop_df <- as.data.frame.table(pop[,,"low"])[,c(2,1,3)] %>% setNames(c('IR','year','pop'))
  reg_df <- as.data.frame.table(Mort.rate.regional[,,1], responseName = 'Total') %>%
              left_join(as.data.frame.table(Mort.rate.regional[,,2], responseName = 'Heat'), by=c('Var1','Var2')) %>%
              left_join(as.data.frame.table(Mort.rate.regional[,,3], responseName = 'Cold'), by=c('Var1','Var2')) %>%
                setNames(c('IR','year','Total_rate','Heat_rate','Cold_rate')) %>%
              left_join(pop_df, by=c('IR','year'))
  reg_df$iso <- as.character(iso_dict[as.character(reg_df$IR)])
  
  write.csv(reg_df,file=paste0(outdir,""%&%scen%&%"_"%&%adapt%&%"_"%&%SSP%&%"_"%&%mdl%&%"_nonba_reg_summary.csv"))

}



## Runner for this file
run_aggregate_main <- function(mdl, SSP, adapt, scen) {
  source("utils.R")
  AggregateProjections_Single(mdl, SSP, adapt, scen)
}


# If called from command line, allow calling the runner with key=value args
if (!interactive()) {
  cli_args <- commandArgs(trailingOnly = TRUE)

  # parser for key=value CLI args
  parse_key_value_args <- function(args) {
    opts <- list()
    for (a in args) {
      if (grepl("=", a)) {
        kv <- strsplit(a, "=")[[1]]
        opts[[kv[1]]] <- kv[2]
      }
    }
    opts
  }

  opts <- parse_key_value_args(cli_args)
  print(opts)

  run_aggregate_main(opts$mdl,opts$SSP,opts$adapt,opts$scen)
}
  


