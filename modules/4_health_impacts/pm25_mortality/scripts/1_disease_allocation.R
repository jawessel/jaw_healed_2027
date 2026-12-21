library(maps)

diseases <- c("COPD", "DB", "IHD", "LC", "LRI", "Stroke")

# read baseline mortality rates for all 6 diseases in year 2015, from GBD 2023
all_mort_0 <- read.csv("../data_inputs/GBD_data/IHME-GBD_2023_DATA-RATE_retrieved102325.csv"), stringsAsFactors = F)

### these mappings are consistent also with "disease_categories.csv" where:
# d corresponds to column "Abbrev"
# disease_map values are column "Name"
# disease_map_IF values are column "ParentAbbrev"
# disease_map_GBD_cat values are column "ParentName"

disease_map <- function(d) {
  if (d == "COPD") return("Chronic obstructive pulmonary disease")
  if (d == "DB") return("Diabetes mellitus type 2")
  if (d == "IHD") return("Ischemic heart disease")
  if (d == "LC") return("Tracheal, bronchus, and lung cancer")
  if (d == "LRI") return("Lower respiratory infections")
  if (d == "Stroke") return("Stroke")
  return(NA)
}
disease_map_IF <- function(d) {
  if (d == "COPD") return("Resp")
  if (d == "DB") return("Diabetes")
  if (d == "IHD") return("CardioVas")
  if (d == "LC") return("MaligNeo")
  if (d == "LRI") return("RespInfec")
  if (d == "Stroke") return("CardioVas")
  return(NA)
}
disease_map_GBD_cat <- function(d) {
  if (d == "COPD") return("Chronic respiratory diseases")
  if (d == "DB") return("Diabetes mellitus")
  if (d == "IHD") return("Cardiovascular diseases")
  if (d == "LC") return("Neoplasms")
  if (d == "LRI") return("Respiratory infections and tuberculosis")
  if (d == "Stroke") return("Cardiovascular diseases")
  return(NA)
}

# Calculate the time-varying base mortality rate (mort_0) for each disease, by country, by age group
# mort_0_d = d_SSP (from IF) * d_mort_0 (from GBD) / d_cat_mort_0 (from GBD)

IFs_sheetnums <- c('LC' = 1,'Stroke' = 2,'IHD' = 2,'DB' = 3,'LRI' = 4,'COPD' = 5)

for (d in diseases) {
  for (i in 1:5) {
    
  ### SAVE OTHER CATEGORIES IN EXCEL FILE AS CSV's ###
    
  # data for 2020-2050
  d_SSP <- read.csv(file.path("../data_inputs/IFs_data",paste0("IFs_v828_",disease_map_IF(d),".csv")), stringsAsFactors = F, header = F)
  d_SSP <- setNames(data.frame(t(d_SSP[,-1])), c("country","category","gender","year","ssp",d_SSP[,1][-c(1:5)]))[,-3]
    
  # data for 2055-2100 (needs changed)
  d_SSP <- read.csv(file.path("../data_inputs/IFs_data",paste0("IFs_v828_",disease_map_IF(d),".csv")), stringsAsFactors = F, header = F)
  d_SSP <- setNames(data.frame(t(d_SSP[,-1])), c("country","category","gender","year","ssp",d_SSP[,1][-c(1:5)]))[,-3]
    
  # combine to get all years (decide whether to split by SSP or not)
  
  d_SSP$country <- c(d_SSP$country[c(-seq(649, 684, 2), -seq(685, 720, 2), -seq(1982, 2017, 2))], rep(NA, 54))
  d_SSP <- d_SSP %>% drop_na()
  d_SSP[, 6:25] <- apply(d_SSP[, 6:25], 2, as.numeric)

  d_SSP <- d_SSP %>% arrange(country, year)
  d_SSP$iso <- iso.alpha(d_SSP$country, 3)
    
  d_SSP <- d_SSP %>% mutate(iso = replace(iso, country == " Democratic Republic of", "COD")) %>%
    mutate(iso = replace(iso, country == " Republic of", "COG")) ### etc. (SHOULDN'T NEED THESE CORRECTIONS ANYMORE, but just in case)
      
    
  d_mort_0 <- all_mort_0 %>% filter(cause == disease_map(d))
  d_mort_0 <- d_mort_0 %>% arrange(location, age) %>% select(-upper, -lower)
  d_mort_0 <- d_mort_0 %>% spread(age, val)
    
  if(d %in% c("COPD", "LRI", "Stroke")) {
    d_mort_0 <- d_mort_0[, c(1:6, 26, 15, 7:14, 16:25)]
  }
    
  else {
    d_mort_0$`Under 5` <- 0
    d_mort_0$`5 to 9` <- 0
    d_mort_0$`10 to 14` <- 0
    d_mort_0 <- d_mort_0[, c(1:6, 24:26, 7:23)]
  }
    
    
  d_mort_0$iso <- iso.alpha(d_mort_0$location, 3)
  d_mort_0 <- d_mort_0 %>% mutate(iso = replace(iso, location == "Federated States of Micronesia", "FSM")) %>%
    mutate(iso = replace(iso, location == "United Kingdom", "GBR"))  ### etc. (SHOULDN'T NEED THESE CORRECTIONS ANYMORE, but just in case)
    
    
  d_cat_mort_0 <- all_mort_0 %>% filter(cause == disease_map_GBD_cat(d))
  d_cat_mort_0 <- d_cat_mort_0 %>% arrange(location, age) %>% select(-upper, -lower)
  d_cat_mort_0 <- d_cat_mort_0 %>% spread(age, val)
  d_cat_mort_0 <- d_cat_mort_0[, c(1:6, 26, 15, 7:14, 16:25)]
  d_cat_mort_0$iso <- d_mort_0$iso
    
  countries_avail <- intersect(d_mort_0$iso, unique(d_SSP$iso))
  d_SSP <- d_SSP %>% filter(iso %in% countries_avail) %>% arrange(year, iso)
  d_mort_0 <- d_mort_0 %>% filter(iso %in% countries_avail) %>% arrange(iso)
  d_cat_mort_0 <- d_cat_mort_0 %>% filter(iso %in% countries_avail) %>% arrange(iso)
    
  # key calculation
  d_SSP_mort_0 <- d_SSP[, 6:25] * 
    d_mort_0[rep(1:nrow(d_mort_0), nrow(d_SSP)/nrow(d_mort_0)), 7:26] / 
    d_cat_mort_0[rep(1:nrow(d_cat_mort_0), nrow(d_SSP)/nrow(d_cat_mort_0)), 7:26]
    
  d_SSP_mort_0 <- cbind(d_SSP$iso, d_SSP$year, d_SSP_mort_0)
    
  colnames(d_SSP_mort_0) <- c("iso", "year", colnames(d_mort_0)[7:26])
    
    write.csv(d_SSP_mort_0, file.path("../data_inputs/HIA/mort_0/", d, "_SSP", i, "_mort_0.csv"), row.names = F)
  }
}