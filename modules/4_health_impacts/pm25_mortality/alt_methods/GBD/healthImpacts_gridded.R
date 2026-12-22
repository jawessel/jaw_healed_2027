# load packages
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(sf)
  library(purrr)
  library(foreign)
})

# file paths, mapping files, etc.
outdir <- file.path(".","gridded_aq_mort_gbd")
if (!dir.exists(outdir)) {dir.create(outdir, recursive = TRUE)}

grid_to_iso <- read.csv("../../../../../data_processing_figure_generation/mapping/inmap_grid_to_iso.csv", stringsAsFactors = F)

diseases <- c("COPD", "DB", "IHD", "LC", "LRI", "Stroke")

# relative risk files
RR_COPD <- read.csv(file.path("..","..","data_inputs","GBD_data","RR","GBD_2019_RR_COPD.csv"), stringsAsFactors = F)
RR_DB <- read.csv(file.path("..","..","data_inputs","GBD_data","RR","GBD_2019_RR_DB.csv"), stringsAsFactors = F)
RR_IHD <- read.csv(file.path("..","..","data_inputs","GBD_data","RR","GBD_2019_RR_IHD.csv"), stringsAsFactors = F)
RR_LC <- read.csv(file.path("..","..","data_inputs","GBD_data","RR","GBD_2019_RR_LC.csv"), stringsAsFactors = F)
RR_LRI <- read.csv(file.path("..","..","data_inputs","GBD_data","RR","GBD_2019_RR_LRI.csv"), stringsAsFactors = F)
RR_Stroke <- read.csv(file.path("..","..","data_inputs","GBD_data","RR","GBD_2019_RR_Stroke.csv"), stringsAsFactors = F)

### baseline mortality files NOTE: UPDATED MORT_0 CSVs WITH IFs v8.28 (see disease_allocation.R, which produces the mort_0 files)
for (d in diseases) {
  for (i in 2:2) { #1:5) { #just SSP2 for now
    d_SSP_mort_0 <- read.csv(paste0("../../data_inputs/HIA/mort_0/", d, "_SSP", i, "_mort_0.csv"), stringsAsFactors = F)
    d_SSP_mort_0 <- d_SSP_mort_0 %>% #rename("iso" = "ISO_A3") %>%
      mutate(iso = replace(iso, iso == 'ROU', 'ROM')) # not necessary but just in case
    assign(paste0(d, "_SSP", i, "_mort_0"), d_SSP_mort_0)
  }
}

### population files NOTE: UPDATED POPULATION CSVs WITH GCAM8.7 DATA
for (i in 2:2) { #1:5) {
  pop_SSP <- read.csv(paste0("../../data_inputs/SSP_data/population/pop_SSP", i, ".csv"), stringsAsFactors = F)
  assign(paste0("pop_SSP", i), pop_SSP)
}

### functions ###

# matching PM results to exposure thresholds
exposure_level <- function(x) {
  levels <- RR_COPD$X
  find_level <- function(x, levels) for (i in 1 : length(levels)) {if(x >= levels[i]) return(i)}
  return(sapply(x, function(x) levels[find_level(x, levels)]))
}

# matching thresholds to relative risk
match_RR_fast <- function(pm2p5, RR, d) {
  # first column of RR has the exposure levels
  x_vals <- RR[, 1]

  if (d %in% c("COPD", "DB", "LC", "LRI")) {
    # approx() does interpolation for the entire vector at once
    pm2p5$RR <- approx(x = x_vals, y = RR[, 2], xout = pm2p5$PM_TOT, rule = 2)$y

  } else { # d %in% "IHD" and "stroke"
    # must loop over age columns, but the interpolation is still vectorized
    for (i_age in 2:ncol(RR)) {
      col_name <- paste0("RR", i_age)
      pm2p5[[col_name]] <- approx(x = x_vals, y = RR[, i_age], xout = pm2p5$PM_TOT, rule = 2)$y
    }
  }
  return(pm2p5)
}

# bias correction
bias_corr <- function(pm, bias) {
  pm2p5 <- left_join(pm, bias, by="grid_id") %>%
    mutate(PM_TOT = PM_TOT + Bias) %>%
    select(-c(Bias))
  return(pm2p5)
}

############################################################################################################################################

### MAIN ANALYSIS

run_grhealthImpacts <- function(scen, scen_ssp=2, correct_bias=TRUE) {
  
  # path to specific scenario queries
  scenarios_path <- file.path("../../../../../intermediate_model_outputs/1_iam/gcam_queried_scenarios",scen)
  bias_adjust_path <- file.path("../../../../../data_processing_figure_generation/mapping")
  
  inmap_bias <- read.csv(file.path(bias_adjust_path,"Bias_2021.csv")) %>%
    select(c(grid_id,Bias)) %>%
    replace_na(list(Bias = 0))
  
  age.str <- get(paste0("pop_SSP", as.numeric(scen_ssp))) %>% filter(!grepl(".*Education$", VARIABLE)) %>% filter(grepl(".*Age.*", VARIABLE))
  age.str <- age.str %>% mutate(VARIABLE = sub(".*Age ", "", VARIABLE)) # %>% rename("X2021" = "X2020") #note: new populations will have 2021 instead
  age.str <- age.str %>% select(REGION,VARIABLE,X2005,X2010,X2015,X2020,X2025,X2030,X2035,X2040,X2045,X2050,X2055,X2060,X2065,X2070,X2075,X2080,X2085,X2090,X2095,X2100)
  
  for (b in c('central','lower','upper')) {
    
    MORT_summary <- list()
    MORT_summary_gridded_all_ages <- list()

    for (year in as.character(c(2020 + seq(0, 16) * 5))) { #for (year in as.character(c(2015,2021,2025 + seq(0, 15) * 5))) { #GCAM8 uses 2021 instead of 2020
  
      res <- read.dbf(file.path(scenarios_path, paste0(scen,"_",year,"_inmap_output_004x003.dbf"))) # read without geometries, a bit faster than st_read(shapefile)
      #res$PM25 <- res$BasePM25 + res$TotalPM25
      res$grid_id <- seq_len(nrow(res))
      pm2p5 <- as.data.frame(res) %>% select(c(grid_id,TotalPM25)) %>% rename("PM_TOT" = "TotalPM25")
      
      pm2p5 <- pm2p5 %>%
        left_join(grid_to_iso, by = "grid_id") %>%
        filter(!is.na(iso)) %>%
        filter(pop > 0)
      
      # bias correction
      if(correct_bias){pm2p5 <- bias_corr(pm2p5, inmap_bias)}
      
      # groupby and get iso-level population to get weights for scaling to SSPs
      iso_pop <- pm2p5 %>%
        group_by(iso) %>%
        summarize(total_pop = sum(pop, na.rm = TRUE), .groups = "drop")
      
      pm2p5 <- pm2p5 %>%
        left_join(iso_pop, by = "iso") %>%
        mutate(pop_weight = pop / total_pop) %>%
        select(-c(pop,total_pop))
      
      pm2p5$expo_level <- exposure_level(pm2p5$PM_TOT)
      
      age.str.year <- age.str %>% select(REGION, VARIABLE, paste0("X", year))
      age.str.year <- age.str.year %>% group_by(REGION, VARIABLE) %>% summarize_all(list(sum)) %>% ungroup() # sum up male and female
      age.str.year <- age.str.year %>% spread(VARIABLE, paste0("X", year)) # get population by age, each country
      
      pm2p5 <- pm2p5 %>% left_join(age.str.year, by = c("iso" = "REGION")) %>% drop_na()
      pm2p5 <- pm2p5 %>% mutate(`95-99` = `95-99` + `100+`)
      pm2p5 <- pm2p5 %>% rename("95+" = "95-99")
      pm2p5 <- pm2p5 %>% select(grid_id,PM_TOT,country,iso,pop_weight,expo_level,`0-4`,`5-9`,`10-14`,`15-19`,`20-24`,`25-29`,`30-34`,`35-39`, 
                                `40-44`, `45-49`, `50-54`, `55-59`, `60-64`, `65-69`, `70-74`, `75-79`, `80-84`, `85-89`, `90-94`, `95+`)
      
      common.region <- intersect(unique(pm2p5$iso), unique(COPD_SSP2_mort_0$iso)) ### note: pm2p5 missing DMA because it's not in SSP pop files (also not in IFs)
      pm2p5 <- pm2p5 %>% filter(iso %in% common.region) %>% arrange(iso) ### pm2p5 missing SGP (Singapore) as separate country, bundled in grid cell structure
      
      if(year=="2020"){y <- "2021"}else{y <- year} #GCAM8 uses 2021 instead of 2020

      for (d in diseases) {
        RR <- get(paste0("RR_", d))
        base.mort.d <- get(paste0(d, "_SSP", as.numeric(scen_ssp), "_mort_0"))
        base.mort.d <- base.mort.d %>% filter(iso %in% common.region, year == !!as.numeric(y))

        if(d %in% c("COPD", "DB", "LC", "LRI")) {
          # determine whether running central case, lower bound, or upper bound
          if(b == 'lower') {RR <- RR[, c(1 + 0:1*2)]} else if(b == 'upper') {RR <- RR[, c(1 + 0:1*3)]} else {RR <- RR[, 1:2]}
          
          pm2p5_d <- match_RR_fast(pm2p5, RR, d)
          colnames(pm2p5_d)[ncol(pm2p5_d)] <- "RR"
          pm2p5_d <- pm2p5_d %>% mutate(AF = (RR - 1) / RR) # calculate AF
          
          base.mort.d <- pm2p5_d %>% select(iso) %>% left_join(base.mort.d, by='iso')
          
          #pm2p5_d * base.mort.d is the product of baseline mortality and attributable fraction. this is where vulnerability adjustments should be made.
          pm2p5_d_mort <- cbind(pm2p5_d[, 1:5], pm2p5_d$pop_weight * pm2p5_d[, 7:26] * base.mort.d[, 3:22] / 1e3 * pm2p5_d$AF * 1e6)
          
        } else { # d in "IHD", "Stroke"
          # determine whether running central case, lower bound, or upper bound
          if(b == 'lower') {RR <- RR[, c(1, 3 + 0:14 * 3)]} else if(b == 'upper') {RR <- RR[, c(1, 4 + 0:14 * 3)]} else {RR <- RR[, c(1, 2 + 0:14 * 3)]}
          
          RR <- cbind(RR[, 1], as.data.frame(matrix(1, nrow(RR), 5)), RR[, -1])
          
          pm2p5_d <- match_RR_fast(pm2p5, RR, d)
          pm2p5_d[, 27:46] <- (pm2p5_d[, 27:46] - 1) / pm2p5_d[, 27:46] # calculate AF

          base.mort.d <- pm2p5_d %>% select(iso) %>% left_join(base.mort.d, by='iso')
          
          ############################################################################################################################################
          #pm2p5_d * base.mort.d is the product of baseline mortality and attributable fraction.
          pm2p5_d_mort <- cbind(pm2p5_d[, 1:5], pm2p5_d$pop_weight * pm2p5_d[, 7:26] * base.mort.d[, 3:22] / 1e3 * pm2p5_d[, 27:46] * 1e6)
          ############################################################################################################################################
        }

        pm2p5_d_mort$YEAR <- y
        
        assign(paste0("pm2p5_", d, "_mort"), pm2p5_d_mort[, c(3:4, 26, 11:25)] %>%
                 group_by(country,iso,YEAR) %>%
                 summarize(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)), .groups="drop"))
        
        assign(paste0("pm2p5_", d, "_mort_gridded_all_ages"), pm2p5_d_mort[, c(1, 3:4, 11:25)] %>%
                                                                mutate(!!as.symbol(y) := rowSums(across(c(colnames(pm2p5_d_mort[11:25]))), na.rm = TRUE)) %>%
                                                                select(c(grid_id,country,iso,!!as.symbol(y))))
      }
      
      MORT_summary[[y]] <- cbind(pm2p5_COPD_mort[, 1:3], pm2p5_COPD_mort[, 4:18] + pm2p5_DB_mort[, 4:18] +
                                      pm2p5_IHD_mort[, 4:18] + pm2p5_LC_mort[, 4:18] +
                                      pm2p5_LRI_mort[, 4:18] + pm2p5_Stroke_mort[, 4:18]) %>%
        data.frame(stringsAsFactors = F)
      
      MORT_summary_gridded_all_ages[[y]] <- cbind(pm2p5_COPD_mort_gridded_all_ages[, 1:3], pm2p5_COPD_mort_gridded_all_ages[, 4, drop=FALSE] +
                                               pm2p5_DB_mort_gridded_all_ages[, 4, drop=FALSE] + pm2p5_IHD_mort_gridded_all_ages[, 4, drop=FALSE] +
                                               pm2p5_LC_mort_gridded_all_ages[, 4, drop=FALSE] + pm2p5_LRI_mort_gridded_all_ages[, 4, drop=FALSE] +
                                               pm2p5_Stroke_mort_gridded_all_ages[, 4, drop=FALSE]) %>%
        data.frame(stringsAsFactors = F)
      
      # writing each year if needed
      # if(b == 'lower') {
      #   write.csv(MORT_summary[[y]], file.path(outdir, paste0(scen,"_",y,"_all_LB.csv")), row.names = F)
      #   write.csv(MORT_summary_gridded_all_ages[[y]], file.path(outdir, paste0(scen,"_",y,"_all_gridded_LB.csv")), row.names = F)
      # } else if(b == 'upper') {
      #   write.csv(MORT_summary[[y]], file.path(outdir, paste0(scen,"_",y,"_all_UB.csv")), row.names = F)
      #   write.csv(MORT_summary_gridded_all_ages[[y]], file.path(outdir, paste0(scen,"_",y,"_all_gridded_UB.csv")), row.names = F)
      # } else {
      #   write.csv(MORT_summary[[y]], file.path(outdir, paste0(scen,"_",y,"_all.csv")), row.names = F)
      #   write.csv(MORT_summary_gridded_all_ages[[y]], file.path(outdir, paste0(scen,"_",y,"_all_gridded.csv")), row.names = F)
      # }
    }
    
    MORT_summary_all <- data.table::rbindlist(MORT_summary)
    MORT_summary_gridded_all <- MORT_summary_gridded_all_ages %>% reduce(inner_join, by = c("grid_id", "country", "iso"))
    
    if(b == 'lower') {
      write.csv(MORT_summary_all, file.path(outdir, paste0(scen,"_all_LB.csv")), row.names = F)
      write.csv(MORT_summary_gridded_all, file.path(outdir, paste0(scen,"_all_gridded_LB.csv")), row.names = F)
    } else if(b == 'upper') {
      write.csv(MORT_summary_all, file.path(outdir, paste0(scen,"_all_UB.csv")), row.names = F)
      write.csv(MORT_summary_gridded_all, file.path(outdir, paste0(scen,"_all_gridded_UB.csv")), row.names = F)
    } else {
      write.csv(MORT_summary_all, file.path(outdir, paste0(scen,"_all.csv")), row.names = F)
      write.csv(MORT_summary_gridded_all, file.path(outdir, paste0(scen,"_all_gridded.csv")), row.names = F)
    }
    
  }
}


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

# If called from command line, parse args and run
if (!interactive()) {
  opts <- parse_key_value_args(commandArgs(trailingOnly = TRUE))
  scenario <- opts$scenario
  run_grhealthImpacts(scen=scenario, scen_ssp=2, correct_bias=TRUE)
  run_grhealthImpacts(scen=scenario, scen_ssp=2, correct_bias=FALSE)
}

# If not, just call the main function
if (!interactive()) {
  run_grhealthImpacts(scen = 'reference')
  run_grhealthImpacts(scen = 'ghg_constr_incLUC_os0')
  run_grhealthImpacts(scen = 'ghg_constr_incLUC_os1')
  run_grhealthImpacts(scen = 'ghg_constr_incLUC_os2')
  run_grhealthImpacts(scen = 'ghg_constr_incLUC_os3')
  run_grhealthImpacts(scen = 'ghg_constr_incLUC_limCCS_strict')
  run_grhealthImpacts(scen = 'ghg_constr_incLUC')
}
