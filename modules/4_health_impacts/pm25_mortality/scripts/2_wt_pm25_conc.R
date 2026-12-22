# load packages
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(sf)
  library(purrr)
  library(foreign)
})

grid_to_iso <- read.csv("../../../../data_processing_figure_generation/mapping/inmap_grid_to_iso.csv", stringsAsFactors = F)

### population files NOTE: UPDATED POPULATION CSVs WITH GCAM8.7 DATA
for (i in 2:2) { #1:5) {
  pop_SSP <- read.csv(paste0("../data_inputs/SSP_data/population/pop_SSP", i, ".csv"), stringsAsFactors = F)
  assign(paste0("pop_SSP", i), pop_SSP)
}

### functions ###
# bias correction
bias_corr <- function(pm, bias) {
  pm2p5 <- left_join(pm, bias, by="grid_id") %>%
    mutate(PM_TOT = PM_TOT + Bias) %>%
    select(-c(Bias))
  return(pm2p5)
}

############################################################################################################################################

### MAIN ANALYSIS (note: set correct_bias = FALSE to get non-bias-corrected)
scen_ssp=2
correct_bias=TRUE

age.str <- get(paste0("pop_SSP", as.numeric(scen_ssp))) %>% filter(!grepl(".*Education$", VARIABLE)) %>% filter(grepl(".*Age.*", VARIABLE))
age.str <- age.str %>% mutate(VARIABLE = sub(".*Age ", "", VARIABLE)) # %>% rename("X2021" = "X2020") #note: new populations will have 2021 instead
age.str <- age.str %>% select(REGION,VARIABLE,X2005,X2010,X2015,X2020,X2025,X2030,X2035,X2040,X2045,X2050,X2055,X2060,X2065,X2070,X2075,X2080,X2085,X2090,X2095,X2100)

global_wt_pm_all <- list()

scenarios <- c("reference","ghg_constr_incLUC_limCCS_strict",
               "ghg_constr_incLUC_os0","ghg_constr_incLUC_os1","ghg_constr_incLUC_os2","ghg_constr_incLUC_os3",
               "ghg_constr_incLUC","ghg_constr_incLUC_limCCS_strong_15C")

for (scen in scenarios) {
  
  # path to specific scenario outputs
  scenarios_path <- file.path("../../../../intermediate_model_outputs/3_air_quality/global_InMAP/",scen)

  inmap_bias <- read.csv(file.path("../../../../data_processing_figure_generation/mapping/Bias_2021.csv")) %>%
    select(c(grid_id,Bias)) %>%
    replace_na(list(Bias = 0))

  wt_pm_summary <- list()
  years <- as.character(c(2020 + seq(0, 16) * 5))

  for (year in years) { #for (year in as.character(c(2015,2021,2025 + seq(0, 15) * 5))) { #GCAM8 uses 2021 instead of 2020
    
    cat(scen, year, "\n")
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
    
    age.str.year <- age.str %>% select(REGION, VARIABLE, paste0("X", year))
    age.str.year <- age.str.year %>% group_by(REGION, VARIABLE) %>% summarize_all(list(sum)) %>% ungroup() # sum up male and female
    age.str.year <- age.str.year %>% spread(VARIABLE, paste0("X", year)) # get population by age, each country
    age.str.year$total <- rowSums(age.str.year[-1], na.rm = TRUE)
    ssp_iso_pop <- age.str.year %>% select(c(REGION,total))
    
    pm2p5 <- pm2p5 %>% left_join(ssp_iso_pop, by = c("iso" = "REGION")) %>% drop_na()
    
    mort_0_iso <- read.csv(paste0("../data_inputs/HIA/mort_0/COPD_SSP2_mort_0.csv"),stringsAsFactors=F) %>% mutate(iso = replace(iso, iso == 'ROU', 'ROM'))
    common.region <- intersect(unique(pm2p5$iso), unique(mort_0_iso$iso)) ### note: pm2p5 missing DMA because it's not in SSP pop files (also not in IFs)
    pm2p5 <- pm2p5 %>% filter(iso %in% common.region) %>% arrange(iso) %>% ### pm2p5 missing SGP (Singapore) as separate country, bundled in grid cell structure
      mutate(gridpop = pop_weight * total) %>%
      mutate(gpop_wt = gridpop / sum(gridpop) ) %>%
      mutate(grid_wt_pm = gpop_wt * PM_TOT)
    
    pop_wt_pm <- sum(pm2p5$grid_wt_pm)
    
    if(year=="2020"){y <- "2021"}else{y <- year} #GCAM8 uses 2021 instead of 2020

    wt_pm_summary[[y]] <- pop_wt_pm

  }
  global_wt_pm_all[[scen]] <- cbind(wt_pm_summary)

  # saving by scenario
  #write.csv(global_wt_pm_all[[scen]], file.path("..","results","inmap_output",paste0(scen,"_global_pop_wt_pm25.csv")), row.names = F)
}

wt_pm_df <- as.data.frame(do.call(cbind, global_wt_pm_all))
wt_pm_df <- data.frame(lapply(wt_pm_df, as.character), stringsAsFactors = FALSE)
colnames(wt_pm_df) <- scenarios
rownames(wt_pm_df) <- c("2021",years[2:length(years)])

if(correct_bias){write.csv(wt_pm_df, file.path("..","outputs","pm2p5","global_pop_wt_pm25.csv"), row.names = T)
}else{write.csv(wt_pm_df, file.path("..","outputs","pm2p5","global_pop_wt_pm25_nonba.csv"), row.names = T)
}




