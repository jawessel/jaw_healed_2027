rm(list=ls()) # clear environment
options(java.parameters = "-Xmx8000m")

library("tidyr")
library("dplyr")
library("readr")
library("tibble")
library("gcamdata")
library("assertthat")

source("./data_inputs/constants_GCAM82.R")
#source("L2_data_names.R")

# Load GCAM regions -----------------------------------------------------------
Region_all <- as_tibble(read.csv("./data_inputs/GCAM_region_names.csv", check.names = F, comment.char = "#")) %>%
  select(region)

#These objects need to be present:
#[1] "region"    "ghgpolicy"    "market"    "constraint.year"    "constraint"

# ---------------------------------------------------------------------------

# Create constraint file 2C GMST ---------------------------------------------------------
ghg_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "GHG") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 63000,
    constraint.year == "2030" ~ 62000,
    constraint.year == "2035" ~ 58000,
    constraint.year == "2040" ~ 52000,
    constraint.year == "2045" ~ 46000,
    constraint.year == "2050" ~ 40000,
    constraint.year == "2055" ~ 35000,
    constraint.year == "2060" ~ 30000,
    constraint.year == "2065" ~ 26000,
    constraint.year == "2070" ~ 22000,
    constraint.year == "2075" ~ 19000,
    constraint.year == "2080" ~ 16000,
    constraint.year == "2085" ~ 14000,
    constraint.year == "2090" ~ 12000,
    constraint.year == "2095" ~ 12000,
    constraint.year >= "2100" ~ 12000)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("ghg_global_constraint_2C.xml") %>%
  add_xml_data(data = ghg_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------

# Create constraint file 2C GMST ALT---------------------------------------------------------
ghg_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "GHG") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 63000,
    constraint.year == "2030" ~ 62000,
    constraint.year == "2035" ~ 58000,
    constraint.year == "2040" ~ 52000,
    constraint.year == "2045" ~ 46000,
    constraint.year == "2050" ~ 40000,
    constraint.year == "2055" ~ 35000,
    constraint.year == "2060" ~ 31000,
    constraint.year == "2065" ~ 27000,
    constraint.year == "2070" ~ 23000,
    constraint.year == "2075" ~ 20000,
    constraint.year == "2080" ~ 17500,
    constraint.year == "2085" ~ 15150, #15250 - 2.00026
    constraint.year == "2090" ~ 14000,
    constraint.year == "2095" ~ 13000,
    constraint.year >= "2100" ~ 12000)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("ghg_global_constraint_2C_alt.xml") %>%
  add_xml_data(data = ghg_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------


# Create constraint file 1.5C GMST ---------------------------------------------------------
ghg_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "GHG") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 63000,
    constraint.year == "2030" ~ 59000,
    constraint.year == "2035" ~ 50000, #50000
    constraint.year == "2040" ~ 37000, #37000 #1098
    constraint.year == "2045" ~ 24000, #25000 #963
    constraint.year == "2050" ~ 16000, #16000 #1700
    constraint.year == "2055" ~ 10000, #10000 #3143
    constraint.year == "2060" ~ 10000, #9500  #1575
    constraint.year == "2065" ~ 9500,  #9500  #557
    constraint.year == "2070" ~ 9500,  #9500  #1824
    constraint.year == "2075" ~ 9000,  #9000  #5621
    constraint.year == "2080" ~ 9000,  #9000  #1579
    constraint.year == "2085" ~ 8500,  #8500  #1838
    constraint.year == "2090" ~ 8000,  #8000  #err
    constraint.year == "2095" ~ 8000,  #8000  #8  ## 8000 #2 #1.49515
    constraint.year >= "2100" ~ 8000)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("ghg_global_constraint_15C.xml") %>%
  add_xml_data(data = ghg_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------

# Create constraint file OS0 ---------------------------------------------------------
ghg_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "GHG") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 63000,
    constraint.year == "2030" ~ 58000,
    constraint.year == "2035" ~ 53000,
    constraint.year == "2040" ~ 47000,
    constraint.year == "2045" ~ 40000,
    constraint.year == "2050" ~ 34000,
    constraint.year == "2055" ~ 29000,
    constraint.year == "2060" ~ 25000,
    constraint.year == "2065" ~ 22000,
    constraint.year == "2070" ~ 22000,
    constraint.year == "2075" ~ 22000,
    constraint.year == "2080" ~ 21000,
    constraint.year == "2085" ~ 21000,
    constraint.year == "2090" ~ 21000,
    constraint.year == "2095" ~ 20000,
    constraint.year >= "2100" ~ 20000)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("ghg_global_constraint_os0.xml") %>%
  add_xml_data(data = ghg_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------

# Create constraint file OS1 ---------------------------------------------------------
ghg_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "GHG") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 63000,
    constraint.year == "2030" ~ 64000,
    constraint.year == "2035" ~ 63000,
    constraint.year == "2040" ~ 59000,
    constraint.year == "2045" ~ 53000,
    constraint.year == "2050" ~ 46000,
    constraint.year == "2055" ~ 38000,
    constraint.year == "2060" ~ 31000,
    constraint.year == "2065" ~ 25000,
    constraint.year == "2070" ~ 20000,
    constraint.year == "2075" ~ 15000,
    constraint.year == "2080" ~ 12000,
    constraint.year == "2085" ~ 10000,
    constraint.year == "2090" ~ 7000,
    constraint.year == "2095" ~ 5000,
    constraint.year >= "2100" ~ 4000)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("ghg_global_constraint_os1.xml") %>%
  add_xml_data(data = ghg_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------

# Create constraint file OS2 ---------------------------------------------------------
ghg_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "GHG") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 63000,
    constraint.year == "2030" ~ 65000,
    constraint.year == "2035" ~ 66000,
    constraint.year == "2040" ~ 64000,
    constraint.year == "2045" ~ 60000,
    constraint.year == "2050" ~ 53000,
    constraint.year == "2055" ~ 44000,
    constraint.year == "2060" ~ 35000,
    constraint.year == "2065" ~ 27000,
    constraint.year == "2070" ~ 19000,
    constraint.year == "2075" ~ 11000,
    constraint.year == "2080" ~ 6000,
    constraint.year == "2085" ~ 2000,
    constraint.year == "2090" ~ 0,
    constraint.year == "2095" ~ -500,
    constraint.year >= "2100" ~ -1000)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("ghg_global_constraint_os2.xml") %>%
  add_xml_data(data = ghg_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------

# Create constraint file OS3 ---------------------------------------------------------
ghg_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "GHG") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 63000,
    constraint.year == "2030" ~ 67000,
    constraint.year == "2035" ~ 69000,
    constraint.year == "2040" ~ 70000,
    constraint.year == "2045" ~ 67000,
    constraint.year == "2050" ~ 61000,
    constraint.year == "2055" ~ 51000,
    constraint.year == "2060" ~ 39000,
    constraint.year == "2065" ~ 28000,
    constraint.year == "2070" ~ 18000,
    constraint.year == "2075" ~ 9000,
    constraint.year == "2080" ~ 2000,
    constraint.year == "2085" ~ 1000,
    constraint.year == "2090" ~ 500,
    constraint.year == "2095" ~ 100,
    constraint.year >= "2100" ~ 100)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("ghg_global_constraint_os3.xml") %>%
  add_xml_data(data = ghg_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------

# Create constraint file CCS ceiling [strong] ---------------------------------------------------------
CCS_global_constraint <- Region_all %>%
  repeat_add_columns(tibble::tibble(constraint.year = unique(MODEL_FUTURE_YEARS))) %>%
  mutate(ghgpolicy = "CCS_ceiling") %>%
  mutate(market = "global") %>%
  mutate(constraint = case_when(
    constraint.year == "2025" ~ 2200,
    constraint.year == "2030" ~ 2300,
    constraint.year == "2035" ~ 2600,
    constraint.year == "2040" ~ 2900,
    constraint.year == "2045" ~ 3200,
    constraint.year == "2050" ~ 3500,
    constraint.year == "2055" ~ 3700,
    constraint.year == "2060" ~ 3850,
    constraint.year == "2065" ~ 3950,
    constraint.year == "2070" ~ 4000,
    constraint.year == "2075" ~ 4000,
    constraint.year == "2080" ~ 4000,
    constraint.year == "2085" ~ 4000,
    constraint.year == "2090" ~ 4000,
    constraint.year == "2095" ~ 4000,
    constraint.year >= "2100" ~ 4000)) #note these are in MtCO2. for example, 5000 MtCO2 = 1.364 GtC

# Create xml file -----------------------------------------------------------

create_xml("CCS_ceiling_global_v8_strong.xml") %>%
  add_xml_data(data = CCS_global_constraint, header = "GHGConstr") %>%
  run_xml_conversion()

# ---------------------------------------------------------------------------
