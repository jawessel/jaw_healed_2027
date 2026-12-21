# MB 2021.08.16; updated May 2024 by PW and MB; updated 2026 JAW

# Misc ------------------------------------------------------------------------
rm(list=ls()) # clear environment
cat("\014") # clear console

# set working directory to project directory so that devtools can be loaded
setwd("C:/Users/jaw22/Documents/gcamdata")
devtools::load_all()

# working directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
working_dir <- getwd()
options(java.parameters = "-Xmx8000m")


# Load libraries and helper files  --------------------------------------------
# library("tidyverse")
library("tidyr")
library("dplyr")
library("readr")
library("tibble")
library("ggplot2")
library("gcamdata")
library("assertthat")

source("./data_inputs/constants_GCAM82.R")
source("./data_inputs/L2_data_names.R")


# Load GCAM regions -----------------------------------------------------------
Region_all <- as_tibble(read.csv("./data_inputs/GCAM_region_names.csv", check.names = F, comment.char = "#")) %>%
  select(region)


# Load and manipulate GCAM data -----------------------------------------------
# BECCS files ----------------------------------------------------------------
# Refining sector files -----------------------------------------------------
L222.GlobalTechCapture_en <- as_tibble(read.csv("./data_inputs/L222.GlobalTechCapture_en.csv", check.names = F, comment.char = "#"))
L222.GlobalTechCoef_en <- as_tibble(read.csv("./data_inputs/L222.GlobalTechCoef_en.csv", check.names = F, comment.char = "#"))

# Hydrogen files ------------------------------------------------------------
L225.GlobalTechCapture_h2 <- as_tibble(read.csv("./data_inputs/L225.GlobalTechCapture_h2.csv", check.names = F, comment.char = "#"))
L225.GlobalTechCoef_h2 <- as_tibble(read.csv("./data_inputs/L225.GlobalTechCoef_h2.csv", check.names = F, comment.char = "#"))

# cement sector files ----------------------------------------------------------
L2321.GlobalTechCapture_cement <- as_tibble(read.csv("./data_inputs/L2321.GlobalTechCapture_cement.csv", check.names = F, comment.char = "#"))
L2321.GlobalTechCoef_cement <- as_tibble(read.csv("./data_inputs/L2321.GlobalTechCoef_cement.csv", check.names = F, comment.char = "#"))

# fertilizer sector files ----------------------------------------------------------
L2322.GlobalTechCapture_Fert <- as_tibble(read.csv("./data_inputs/L2322.GlobalTechCapture_Fert.csv", check.names = F, comment.char = "#"))
L2322.GlobalTechCoef_Fert <- as_tibble(read.csv("./data_inputs/L2322.GlobalTechCoef_Fert.csv", check.names = F, comment.char = "#"))

# Iron/steel sector files ----------------------------------------------------------
L2323.GlobalTechCapture_iron_steel <- as_tibble(read.csv("./data_inputs/L2323.GlobalTechCapture_iron_steel.csv", check.names = F, comment.char = "#"))
L2323.GlobalTechCoef_iron_steel <- as_tibble(read.csv("./data_inputs/L2323.GlobalTechCoef_iron_steel.csv", check.names = F, comment.char = "#"))

# Chemical sector files -----------------------------------------------------
L2325.GlobalTechCapture_chemical <- as_tibble(read.csv("./data_inputs/L2325.GlobalTechCapture_chemical.csv", check.names = F, comment.char = "#"))
L2325.GlobalTechEff_chemical <- as_tibble(read.csv("./data_inputs/L2325.GlobalTechEff_chemical.csv", check.names = F, comment.char = "#"))

# Aluminum sector files ----------------------------------------------------------
L2326.GlobalTechCapture_aluminum <- as_tibble(read.csv("./data_inputs/L2326.GlobalTechCapture_aluminum.csv", check.names = F, comment.char = "#"))
L2326.GlobalTechCoef_aluminum <- as_tibble(read.csv("./data_inputs/L2326.GlobalTechCoef_aluminum.csv", check.names = F, comment.char = "#"))

# Paper sector files ----------------------------------------------------------
L2327.GlobalTechCapture_paper <- as_tibble(read.csv("./data_inputs/L2327.GlobalTechCapture_paper.csv", check.names = F, comment.char = "#"))
L2327.GlobalTechCoef_paper <- as_tibble(read.csv("./data_inputs/L2327.GlobalTechCoef_paper.csv", check.names = F, comment.char = "#"))


# Power sector files --------------------------------------------------------
# With cooling techs -------------------------------------------------------
L2233.GlobalTechCapture_elec_cool <- as_tibble(read.csv("./data_inputs/L2233.GlobalTechCapture_elec_cool.csv", check.names = F, comment.char = "#"))
L2233.GlobalTechEff_elec_cool <- as_tibble(read.csv("./data_inputs/L2233.GlobalTechEff_elec_cool.csv", check.names = F, comment.char = "#"))


# DAC files ------------------------------------------------------------------
L262.GlobalTechCapture_dac <- as_tibble(read.csv("./data_inputs/L262.GlobalTechCapture_dac.csv", check.names = F, comment.char = "#"))
L262.GlobalTechCoef_dac_ssp2 <- as_tibble(read.csv("./data_inputs/L262.GlobalTechCoef_dac_ssp2.csv", check.names = F, comment.char = "#"))


# Carbon coefficients ----------------------
L202.CarbonCoef <- as_tibble(read.csv("./data_inputs/L202.CarbonCoef.csv", check.names = F, comment.char = "#"))
L262.CarbonCoef_dac  <- as_tibble(read.csv("./data_inputs/L262.CarbonCoef_dac.csv", check.names = F, comment.char = "#"))
### note: according to inst/extdata/emissions/A_PrimaryFuelCCoef.csv, Carbon Coef for "regional woodpulp for energy" = 23 (same as regional biomass)

CarbonCoef <- bind_rows(L202.CarbonCoef,
                        L262.CarbonCoef_dac)%>%
  # these are universal - drop region and get distinct entries
  select(-region) %>%
  distinct() %>%
  bind_rows(tibble(PrimaryFuelCO2Coef.name=c('regional woodpulp for energy'),PrimaryFuelCO2Coef=c(23)))


# Convert coefficients into efficiencies for consistency ----------------------
L222.GlobalTechEff_en <- L222.GlobalTechCoef_en %>%
  mutate(efficiency = 1 / coefficient)

L225.GlobalTechEff_h2 <- L225.GlobalTechCoef_h2 %>%
  mutate(efficiency = 1 / coefficient)

L2321.GlobalTechEff_cement <- L2321.GlobalTechCoef_cement %>%
  mutate(efficiency = 1 / coefficient)

L2322.GlobalTechEff_Fert <- L2322.GlobalTechCoef_Fert %>%
  mutate(efficiency = 1 / coefficient)

L2323.GlobalTechEff_iron_steel <- L2323.GlobalTechCoef_iron_steel %>%
  mutate(efficiency = 1 / coefficient)

L2326.GlobalTechEff_aluminum <- L2326.GlobalTechCoef_aluminum %>%
  mutate(efficiency = 1 / coefficient)

L2327.GlobalTechEff_paper <- L2327.GlobalTechCoef_paper %>%
  mutate(efficiency = 1 / coefficient)

L262.GlobalTechEff_dac_ssp2 <- L262.GlobalTechCoef_dac_ssp2 %>%
  mutate(efficiency = 1 / coefficient)


# Store all sectoral efficiencies in one file ---------------------------------
GlobalTechEff <- bind_rows(L2321.GlobalTechEff_cement,
                           L2322.GlobalTechEff_Fert,
                           L2323.GlobalTechEff_iron_steel,
                           L2325.GlobalTechEff_chemical,
                           L2326.GlobalTechEff_aluminum,
                           L2327.GlobalTechEff_paper,
                           L225.GlobalTechEff_h2,
                           L222.GlobalTechEff_en) %>%
  filter(grepl("CCS", technology)) %>%
  bind_rows(L2233.GlobalTechEff_elec_cool) %>%
  filter(grepl("CCS", technology)) %>%
  bind_rows(L262.GlobalTechEff_dac_ssp2) %>%
  filter(year >= 2025,
         year <= 2100,
         technology != "no DAC") %>%
  # select(-units, -coefficient) %>%
  select(-coefficient) %>%
  # filter for inputs that are biomass or "air CO2" if CDR only
  filter(minicam.energy.input %in% c("regional biomass",
                                     "delivered biomass",
                                     "regional woodpulp for energy",
                                     "regional natural gas",
                                     "wholesale gas",
                                     "delivered coal",
                                     "regional coal",
                                     "refined liquids industrial",
                                     "limestone",
                                     #"process heat cement",
                                     #"H2 industrial",
                                     "airCO2"))

# # produce list of sectors represented
CCS_sectors <- distinct(GlobalTechEff, sector.name)


# Store all sectoral carbon capture coefficients in one file ------------------
GlobalTechCapture <- L222.GlobalTechCapture_en %>%
  bind_rows(L2233.GlobalTechCapture_elec_cool,
            L225.GlobalTechCapture_h2,
            L2321.GlobalTechCapture_cement,
            L2322.GlobalTechCapture_Fert,
            L2323.GlobalTechCapture_iron_steel,
            L2325.GlobalTechCapture_chemical,
            L2326.GlobalTechCapture_aluminum,
            L2327.GlobalTechCapture_paper) %>%
  filter(grepl("CCS", technology)) %>%
  bind_rows(L262.GlobalTechCapture_dac) %>%
  filter(year >= 2025,
         year <= 2100) %>%
  select(-storage.market)

#phc_h2ind <- GlobalTechEff[c(17:32,113:128),] %>% # manually remove some rows (process heat cement, H2 industrial for BLASTFUR CCS with hydrogen)
#  left_join(GlobalTechCapture, by = c("sector.name", "subsector.name", "technology", "year"))


# Join the two above dfs into one df ------------------------------------------
GlobalTechEff_join <- GlobalTechEff[-c(17:32,113:128),] %>% # manually remove some rows (process heat cement, H2 industrial)
  left_join_error_no_match(GlobalTechCapture,
                           by = c("sector.name", "subsector.name", "technology", "year")) %>%
  # bind_rows(phc_h2ind) %>% # adding back aforementioned rows if data available
  # set carbon coefficients for inputs & outputs
  # inputs first
  left_join_error_no_match(CarbonCoef, by = c("minicam.energy.input" = "PrimaryFuelCO2Coef.name")) %>%
  rename(Ccoef.in = PrimaryFuelCO2Coef) %>%
  mutate(Ccoef.in = Ccoef.in / efficiency) %>%
  # outputs second
  left_join_error_no_match(CarbonCoef, by = c("sector.name" = "PrimaryFuelCO2Coef.name"),
                           # this will return a bunch of NAs, which are all outputs with zero carbon content
                           ignore_columns = "PrimaryFuelCO2Coef") %>%
  replace_na(list(PrimaryFuelCO2Coef = 0)) %>%
  rename(Ccoef.out = PrimaryFuelCO2Coef) %>%
  # mutate(Ccoef.in = 23 / efficiency,
  #        Ccoef.out = if_else(sector.name == "refining", 19.6, 0),
  mutate(sequestration = round((Ccoef.in - Ccoef.out) * remove.fraction * 44/12, 2)) %>%
  mutate(Non.CO2 = "CCS") %>%
  rename(supplysector = sector.name,
         subsector = subsector.name,
         stub.technology = technology,
         emiss.coeff = sequestration)


# Add all GCAM regions ---------------------------------------------
CCS_OutputEmissCoeff_global <- GlobalTechEff_join %>%
  repeat_add_columns(tibble::tibble(region = unique(Region_all$region))) %>%
  select(LEVEL2_DATA_NAMES$OutputEmissCoeff)


# Create market xml file -----------------------------------------------------
# Global
create_xml("../addon/CCS_mkt_global.xml") %>%
  add_xml_data(data = CCS_OutputEmissCoeff_global, header = "OutputEmissCoeff") %>%
  run_xml_conversion()

# Create ceiling file ---------------------------------------------------------
CCS_ceiling_global <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "CCS_ceiling") %>%
  # this object name needs to match linked.policy object name in variable CCS_link_global
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year <= "2020" ~ 0,
    constraint.year == "2025" ~ 2500,
    constraint.year == "2030" ~ 3100,
    constraint.year == "2035" ~ 3900,
    constraint.year == "2040" ~ 4900,
    constraint.year == "2045" ~ 6100,
    constraint.year == "2050" ~ 7500,
    constraint.year == "2055" ~ 9100,
    constraint.year == "2060" ~ 10500,
    constraint.year == "2065" ~ 11600,
    constraint.year == "2070" ~ 12400,
    constraint.year == "2075" ~ 13000,
    constraint.year == "2080" ~ 13500,
    constraint.year == "2085" ~ 13900,
    constraint.year == "2090" ~ 14300,
    constraint.year == "2095" ~ 14600,
    constraint.year >= "2100" ~ 14800)) #note this is in MtCO2. for example, 5000 MtCO2 = 1.364 GtC


# Create xml files -----------------------------------------------------------
#These objects need to be present:
#$GHGConstr
#[1] "region"          "ghgpolicy"       "market"          "constraint.year" "constraint"

# Global
create_xml("../addon/CCS_ceiling_global_v8.xml") %>%
  add_xml_data(data = CCS_ceiling_global, header = "GHGConstr") %>%
  run_xml_conversion()


# Create link files -----------------------------------------------------------
# These objects need to be present:
#$GHGConstrLink
#[1] "region"            "linked.ghg.policy" "price.adjust"      "demand.adjust"     "market"            "linked.policy"     "price.unit"        "output.unit"

# Global
CCS_link_global_2025 <- Region_all %>%
  mutate(linked.ghg.policy = "CCS") %>%
  mutate(price.adjust.year.fillout = 2025) %>%
  mutate(price.adjust = 1) %>%
  mutate(demand.adjust.year.fillout = 2025) %>%
  mutate(demand.adjust = 1)

CCS_link_global <- Region_all %>%
  mutate(linked.ghg.policy = "CCS") %>%
  mutate(price.adjust.year.fillout = 1975) %>%
  mutate(price.adjust = 0) %>%
  mutate(demand.adjust.year.fillout = 1975) %>%
  mutate(demand.adjust = 0) %>%

  rbind(CCS_link_global_2025) %>%
  mutate(market = "global") %>%
  mutate(linked.policy = "CCS_ceiling") %>%
  # this object name needs to match ghgpolicy object name in variable CCS_ceiling_global
  mutate(price.unit = "1990$/tCO2") %>%
  mutate(output.unit = "MTCO2")


# Create xml files ------------------------------------------------------------
# These objects need to be present:
#$GHGConstrLinkAdj
#[1] "region"                     "linked.ghg.policy"          "price.adjust.year.fillout"  "price.adjust"               "demand.adjust.year.fillout" "demand.adjust"

# Global
create_xml("../addon/CCS_link_global.xml") %>%
  add_xml_data(data = CCS_link_global, header = "GHGConstrLinkAdj") %>%
  add_xml_data(data = CCS_link_global, header = "GHGConstrLink") %>%
  run_xml_conversion()

