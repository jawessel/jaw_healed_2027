
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

### NOTE: UPDATED POPULATION CSV's WITH GCAM8.7 DATA
for (i in 2:2) { #1:5) {
  pop_SSP <- read.csv(paste0("../data_inputs/SSP_data/population/pop_SSP", i, ".csv"), stringsAsFactors = F)
  assign(paste0("pop_SSP", i), pop_SSP)
}

### MAIN ANALYSIS

run_healthImpacts <- function(scen, srm = FALSE) {

  # path to specific scenario queries
  scenarios_path <- file.path("../../../../../","intermediate_model_outputs","1_iam","gcam_queried_scenarios",scen)
  scen_ssp <- 2

  for (b in c('central','lower','upper')) {

############################################################################################################################################

    # Heat Impact Assessment

    # general equation: temperature_induced_excess_deaths_{country,year,age group} =
    #     beta_{region}  x  temperature_change_{year,[country?]}  x  baseline_mortality_{country,year,age group}  x  population{country,year,age group}

    # beta represents: "a point estimate representing the net change in all-cause mortality risk per degree Celsius of globally averaged surface temperatures"
    # there is also a standard error reported for computing confidence intervals

    # read in heat mortality coefficients (beta)
    heat_coef <- read.csv(file.path("../","data_inputs","temperature_impacts_data","linear","heat_mortality_coefficients.csv"), stringsAsFactors = F, fileEncoding="UTF-8-BOM")

    # read in temperature change (global mean air temperature corresponds to globally averaged temperature anomaly at 2m height, relative to 1850-1900 mean)
    ifelse(srm==TRUE, global_temp <- read.csv(file.path(scenarios_path,paste0(scen,"_global_mean_surface_temperature_srm.csv"))),
                      global_temp <- read.csv(file.path(scenarios_path,paste0(scen,"_global_mean_surface_temperature.csv"))))

    ### READ IN BASE TEMPERATURE TO COMPARE CHANGES WITH ###
    # if no value (or zero) is read in, assume comparison with pre-industrial
    #base_temp <- 0.9520256999999999 # taken as global mean near-surface air temperature averaged over 2000-2019, to be consistent with Zhao et al., 2021
    base_temp <- 0 # Hector defines this base as the average GMST between 1850-1900

    ##### PERFORM SUBTRACTION ON TEMPERATURES HERE #####
    global_temp <- global_temp %>% mutate(`value` = `value` - base_temp)

    # map heat_coef to country
    ### note: need to use Chen et al. for age-specific baseline mortality corrections
    region_mapping_heat <- read.csv("country_to_heat_region.csv") %>% filter(iso %in% common.region)
    heat_beta_country <- region_mapping_heat %>%
      left_join(heat_coef, by = "MimiGIVE_region") %>%
      select(-c("country","MimiGIVE_region","Cromar_region")) %>%
      # use published CI estimates (approximately equal to point estimate +/- 1.96*SE)
      mutate(`LowerCI_net` = `LowerCI_net` - 1, `UpperCI_net` = `UpperCI_net` - 1)

    # read in all-cause mort_0 for specific SSP, by country and age group and year (units are in deaths/thousand)
    ifs_temp1 <- read.csv(file.path("../../../pm25_mortality","data_inputs","IFs_data",paste0("IFs_v828_AllCause_SSP",scen_ssp,"_to2050.csv")),stringsAsFactors=F,header=F,fileEncoding="UTF-8-BOM")
    ifs_temp2 <- read.csv(file.path("../../../pm25_mortality","data_inputs","IFs_data",paste0("IFs_v828_AllCause_SSP",scen_ssp,"_to2100.csv")),stringsAsFactors=F,header=F,fileEncoding="UTF-8-BOM")
    ifs_temp1$V1 <- c("country","type","sex","year","ssp",ifs_temp1$V1[-c(1,2,3,4,5)])
    ifs_temp2$V1 <- c("country","type","sex","year","ssp",ifs_temp2$V1[-c(1,2,3,4,5)])
    ifs_temp <- merge(ifs_temp1, ifs_temp2, by='V1')
    n <- ifs_temp$V1
    all_cause_mort_0 <- as.data.frame(t(ifs_temp[,-1]))
    colnames(all_cause_mort_0) <- n
    all_cause_mort_0 <- all_cause_mort_0 %>% select(c("country","ssp","year","Infants","1- 4", "5- 9", n[!n %in% "5- 9"][2:20]))
    all_cause_mort_0[-c(1,2)] <- lapply(all_cause_mort_0[-c(1,2)], function(x) as.numeric(x))
    all_cause_mort_0 <- all_cause_mort_0 %>% mutate(`Infants` = `Infants`/2 + `1- 4`/2) %>% rename("under5" = "Infants", "over95" = "95- 99") %>% select(-`1- 4`)
    rownames(all_cause_mort_0) <- NULL

    # set 2015 all cause mortality equal to 2020, as 2020 is the earliest year available in current IFs version
    mort_0_hind <- all_cause_mort_0 %>% filter(year==2020) %>% mutate(year=2015)
    all_cause_mort_0 <- bind_rows(mort_0_hind,all_cause_mort_0)

    ### note: in IFs but not common.region: MNE, XKX, KIR, HKG, DOM
    # mapping IFs country names to ISO, then filter common.region and filter specific years (2021 vs. 2020; use 2099 if 2100 values for IFs have errors)
    IFs_mapping <- read.csv(file.path("../../../../../data_processing_figure_generation","mapping","IFs_country_to_iso.csv"),fileEncoding="UTF-8-BOM")

    # merge dataframes
    mort_beta_temp <- all_cause_mort_0 %>%
      # join with country-iso mapper
      left_join(IFs_mapping, by="country") %>%
      filter(iso %in% common.region) %>%
      filter(year %in% c(2015,2021,2025 + seq(0, 14) * 5, 2099)) %>%
      # join with heat impact coefficients
      left_join(heat_beta_country, by="iso")
    mort_beta_temp <- mort_beta_temp %>%
      select(c("iso",colnames(mort_beta_temp)[!colnames(mort_beta_temp) %in% "iso"])) %>%
      # join with temperature query
      left_join(global_temp[c("year","value")], by="year") %>%
      rename("tempC" = "value") %>%
      mutate(year = replace(year, year == 2099, 2100)) %>% ### note: make years consistent for either 2099 or 2100, depends on IFs data
      arrange(iso, year) %>% select(-c(country,ssp)) %>%
      group_by(iso,year) %>%  summarise(across(where(is.numeric), mean), .groups = 'drop')

    ### NOTE: SCG needs fixed to separate Serbia and Montenegro. currently neither are in final heat mortality

    # read in population by country, year, age group (in millions)
    ### note: could determine 2021 population and recheck after updating common.region
    pop_df <- read.csv(file.path("../../../pm25_mortality","data_inputs","SSP_data","pop_propn_ssp_country_age.csv"),stringsAsFactors=F,fileEncoding="UTF-8-BOM") %>%
      #mutate(`ISO`=toupper(`ISO`)) %>%
      select(-c(Country,tot_pop_millions,propn)) %>%
      rename("ssp" = "Scenario", "iso" = "ISO", "year" = "Year") %>%
      filter(ssp == paste0("SSP",scen_ssp), iso %in% common.region) %>%
      mutate(`Age` = gsub("Age ", "", `Age`)) %>%
      mutate(`Age` = gsub("-", "- ", `Age`)) %>%
      mutate(Age = replace(Age, Age == '0- 4', 'under5')) %>%
      mutate(year = replace(year, year == 2020, 2021)) %>% ### note: make years consistent for either 2020 or 2021, depends on GCAM version
      filter(year %in% c(2015,2021,2025 + seq(0, 14) * 5, 2100)) %>%
      pivot_wider(id_cols= c(ssp,iso,year),
                  names_from = Age,
                  values_from = grp_pop_millions) %>%
      mutate(`100+` = `100+` + `95- 99`) %>%
      rename("over95" = "100+") %>%
      select(-`95- 99`) %>%
      select(c("iso","year",colnames(mort_beta_temp)[3:22])) %>% # messy column selection based on the order/naming of columns in mort_beta_temp
      arrange(iso, year)

    # compute excess deaths
    labels <- c('central' = '','lower' = '_LB','upper' = '_UB')
    terms <- c('central' = 'Coefficient_net','lower' = 'LowerCI_net','upper' = 'UpperCI_net')

    # 1. multiply mort_0 and population matrices (in the second term, length(colnames(pop_df)) is used because mort_beta_temp has additional columns)
    #     also multiply by 1000 to match units between population (millions) and baseline mortality (deaths/thousand)
    mort_x_pop <- pop_df[colnames(pop_df)[3:length(colnames(pop_df))]] * mort_beta_temp[colnames(mort_beta_temp)[3:length(colnames(pop_df))]] * 1000
    # 2. multiply by beta column of mort_beta_temp
    mort_x_pop_x_beta <- mort_x_pop * as.vector(mort_beta_temp[[terms[b]]])
    # 3. multiply by temperature column (tempC) of mort_beta_temp
    heat_mort_summary <- mort_x_pop_x_beta * as.vector(mort_beta_temp$tempC)
    heat_mort_summary <- heat_mort_summary %>%
      mutate(iso = pop_df$iso, year = pop_df$year) %>%
      select(c(iso,year,colnames(mort_x_pop)))

    tot_pop <- pop_df %>%
      pivot_longer(cols = colnames(mort_x_pop), names_to = "age", values_to = "pop") %>%
      group_by(year) %>% summarise(pop = sum(pop))

    heat_mort_tot <- heat_mort_summary %>%
      pivot_longer(cols = colnames(mort_x_pop), names_to = "age", values_to = "excess_deaths") %>%
      group_by(year) %>% summarise(excess_deaths = sum(excess_deaths)) %>%
      left_join(tot_pop, by = "year") %>%
      mutate(deaths_per_million = excess_deaths / tot_pop$pop)

    # colnames(heat_mort_sum) <- gsub("- ", "to", colnames(heat_mort_sum))
    colnames(heat_mort_summary) <- gsub("- ", "to", colnames(heat_mort_summary))
    if (srm==TRUE) {
      write.csv(heat_mort_summary, file.path("lin_heat_mort", paste0(scen,"_srm_all_countries",labels[[b]],".csv")), row.names = F)
      write.csv(heat_mort_tot, file.path("lin_heat_mort", paste0(scen,"_srm_global_total",labels[[b]],".csv")), row.names = F)
    } else {
      write.csv(heat_mort_summary, file.path("lin_heat_mort", paste0(scen,"_all_countries",labels[[b]],".csv")), row.names = F)
      write.csv(heat_mort_tot, file.path("lin_heat_mort", paste0(scen,"_global_total",labels[[b]],".csv")), row.names = F)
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
  run_healthImpacts(scen = opts$scenario, srm = opts$srm)
}


run_healthImpacts(scen = 'reference', srm = FALSE)
run_healthImpacts(scen = 'reference', srm = TRUE) # reference_srm
run_healthImpacts(scen = 'ghg_constr_incLUC_os0', srm = FALSE)
run_healthImpacts(scen = 'ghg_constr_incLUC_os1', srm = FALSE)
run_healthImpacts(scen = 'ghg_constr_incLUC_os2', srm = FALSE)
run_healthImpacts(scen = 'ghg_constr_incLUC_os3', srm = FALSE)
run_healthImpacts(scen = 'ghg_constr_incLUC_limCCS_strict', srm = FALSE)
