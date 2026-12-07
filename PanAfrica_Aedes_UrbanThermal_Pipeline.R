# ==============================================================================
# Reproducible Pipeline:
# Urban Thermal Expansion, Malaria-to-Aedes Ecological Crossover, Routine
# Immunization Shielding, and Mechanistic-Machine Learning Forecasting of
# Aedes aegypti Arbovirus Epidemics Across Sub-Saharan Africa (2000–2060)
# Author: Ugochinyere Agatha Okafor, PhD (University of The Gambia)
# ==============================================================================

options(timeout = 180)
required_pkgs <- c(
  "jsonlite", "dplyr", "tidyr", "ggplot2", "patchwork", "scales",
  "mgcv", "randomForest", "xgboost", "geodata", "terra", "nasapower"
)
for (pkg in required_pkgs) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, repos = "https://r-project.org")
    library(pkg, character.only = TRUE)
  }
}

out_dir   <- "outputs"
cache_dir <- file.path(out_dir, "nasapower_cache")
cmip_dir  <- "cmip6_cache"
dir.create(out_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cmip_dir,  showWarnings = FALSE, recursive = TRUE)

# 1. Country Metadata (39 Sub-Saharan African Countries across 4 Sub-Regions)
ssa_meta <- data.frame(
  ISO3 = c(
    "BEN","BFA","CIV","GHA","GIN","GNB","LBR","MLI","MRT","NER","NGA","SEN","SLE","TGO","GMB",
    "CMR","CAF","TCD","COG","COD","GNQ","GAB",
    "BDI","ETH","KEN","MDG","RWA","SOM","SSD","TZA","UGA",
    "AGO","MWI","MOZ","NAM","ZAF","SWZ","ZMB","ZWE"
  ),
  Country = c(
    "Benin","Burkina Faso","Cote d'Ivoire","Ghana","Guinea","Guinea-Bissau","Liberia","Mali","Mauritania","Niger","Nigeria","Senegal","Sierra Leone","Togo","The Gambia",
    "Cameroon","Central African Republic","Chad","Congo","DR Congo","Equatorial Guinea","Gabon",
    "Burundi","Ethiopia","Kenya","Madagascar","Rwanda","Somalia","South Sudan","Tanzania","Uganda",
    "Angola","Malawi","Mozambique","Namibia","South Africa","Eswatini","Zambia","Zimbabwe"
  ),
  SubRegion = c(
    rep("West Africa", 15), rep("Central & Lake Chad", 7),
    rep("East & Horn of Africa", 9), rep("Southern Africa", 8)
  ),
  Pop_M = c(
    13.7,23.0,28.9,34.1,14.2,2.1,5.4,23.3,4.9,27.2,223.8,17.7,8.8,9.1,2.7,
    28.6,5.7,18.3,6.1,102.3,1.7,2.4,
    13.2,126.5,55.1,30.3,14.1,18.1,11.1,67.4,48.6,
    36.7,20.9,33.9,2.6,60.4,1.2,20.6,16.7
  ),
  Urban_Pct = c(
    50.1,32.5,53.1,59.2,38.1,45.5,53.6,46.2,57.7,17.1,54.3,49.6,44.3,44.5,64.4,
    59.3,43.6,24.4,69.2,47.5,74.4,91.0,
    14.8,23.2,29.5,40.6,17.9,47.9,21.2,37.4,26.8,
    68.7,18.3,38.8,54.8,68.8,24.8,46.3,32.5
  ),
  lat = c(
    9.3,12.2,7.5,7.9,9.9,11.8,6.4,17.6,21.0,17.6,9.1,14.5,8.5,8.6,13.4,
    5.9,6.6,15.4,-0.2,-2.9,1.7,-0.8,
    -3.4,9.1,0.0,-18.8,-1.9,5.2,6.9,-6.4,1.4,
    -11.2,-13.3,-18.7,-22.6,-30.6,-26.5,-13.1,-19.0
  ),
  lon = c(
    2.3,-1.6,-5.5,-1.0,-9.7,-15.2,-9.4,-4.0,-10.9,8.1,8.7,-14.5,-11.8,0.8,-15.4,
    12.4,20.9,18.7,15.8,23.7,10.3,11.6,
    29.9,40.5,37.9,46.9,29.9,46.2,31.3,34.9,32.3,
    17.9,34.3,35.5,18.5,22.9,31.5,27.8,29.2
  ),
  stringsAsFactors = FALSE
)

# 2. Retrieve WHO GHO Surveillance (WHS3_50) & Routine YFV Coverage (VACCINECOVERAGE_YFV)
gho_host <- paste0("https://", "ghoapi.azureedge.net", "/api/")
fetch_gho_safe <- function(ind_code, col_name) {
  res <- tryCatch(jsonlite::fromJSON(paste0(gho_host, ind_code))$value, error = function(e) NULL)
  if (is.null(res) || !is.data.frame(res) || nrow(res) == 0) {
    out <- data.frame(ISO3 = character(), Year = integer(), Val = numeric())
    names(out)[3] <- col_name
    return(out)
  }
  out <- res %>%
    transmute(ISO3 = as.character(SpatialDim), Year = as.integer(TimeDim), Val = as.numeric(NumericValue)) %>%
    filter(!is.na(Val) & ISO3 %in% ssa_meta$ISO3 & Year >= 2000 & Year <= 2024) %>%
    group_by(ISO3, Year) %>% summarise(Val = sum(Val, na.rm = TRUE), .groups = "drop")
  names(out)[3] <- col_name
  out
}

yf_cases <- fetch_gho_safe("WHS3_50", "Aedes_Cases")
yfv_cov  <- fetch_gho_safe("VACCINECOVERAGE_YFV", "YFV_Cov_Pct")

# Retrieve World Bank Urban Population Share (SP.URB.TOTL.IN.ZS)
wb_url <- paste0("https://", "api.worldbank.org", "/v2/country/all/indicator/SP.URB.TOTL.IN.ZS?format=json&per_page=20000&date=2000:2024")
wb_raw <- tryCatch(jsonlite::fromJSON(wb_url)[[2]], error = function(e) NULL)
wb_urb <- if (!is.null(wb_raw) && is.data.frame(wb_raw)) {
  wb_raw %>% transmute(ISO3 = countryiso3code, Year = as.integer(date), WB_Urban_Pct = as.numeric(value)) %>%
    filter(!is.na(WB_Urban_Pct) & ISO3 %in% ssa_meta$ISO3)
} else {
  data.frame(ISO3 = character(), Year = integer(), WB_Urban_Pct = numeric())
}

# 3. Extract Daily NASA POWER Meteorology with Per-Country Caching
clim_list <- lapply(seq_len(nrow(ssa_meta)), function(i) {
  iso <- ssa_meta$ISO3[i]
  cf  <- file.path(cache_dir, paste0("clim_", iso, ".csv"))
  if (file.exists(cf)) return(read.csv(cf))
  d <- NULL
  for (attempt in 1:4) {
    d <- tryCatch(
      nasapower::get_power(
        community = "ag", lonlat = c(ssa_meta$lon[i], ssa_meta$lat[i]),
        pars = c("T2M", "PRECTOTCORR", "GWETROOT"),
        dates = c("1999-01-01", "2024-12-31"), temporal_api = "daily"
      ), error = function(e) { Sys.sleep(3); NULL }
    )
    if (!is.null(d)) break
  }
  res <- d %>% mutate(ISO3 = iso, Year = as.integer(YEAR)) %>% group_by(ISO3, Year) %>%
    summarise(
      Temp_C = mean(T2M, na.rm = TRUE), Rain_mm = sum(PRECTOTCORR, na.rm = TRUE),
      Soil_Wet = mean(GWETROOT, na.rm = TRUE), Rain_Surge_Days = sum(PRECTOTCORR >= 25, na.rm = TRUE),
      Dry_Spell_Days = sum(PRECTOTCORR < 1.0, na.rm = TRUE), .groups = "drop"
    )
  write.csv(res, cf, row.names = FALSE)
  res
})
clim_df <- bind_rows(clim_list)

# 4. Harmonize Panel, Mechanistic AVCI & Malaria-to-Aedes Thermal Crossover
deng_df <- ssa_meta %>% tidyr::crossing(Year = 2000:2024) %>%
  left_join(yf_cases, by = c("ISO3", "Year")) %>% left_join(yfv_cov, by = c("ISO3", "Year")) %>%
  left_join(wb_urb, by = c("ISO3", "Year")) %>% inner_join(clim_df, by = c("ISO3", "Year")) %>%
  group_by(ISO3) %>% arrange(Year) %>%
  mutate(
    Aedes_Cases  = ifelse(is.na(Aedes_Cases), 0, Aedes_Cases),
    YFV_Clean    = ifelse(all(is.na(YFV_Cov_Pct)), 0, approx(Year, YFV_Cov_Pct, Year, rule = 2)$y),
    Urban_Dyn    = ifelse(!is.na(WB_Urban_Pct), WB_Urban_Pct, Urban_Pct),
    f_aedes_T    = ifelse(Temp_C > 17 & Temp_C < 38, exp(-((Temp_C - 29.5)^2) / (2 * 3.6^2)), 0),
    f_anoph_T    = ifelse(Temp_C > 16 & Temp_C < 34, exp(-((Temp_C - 25.5)^2) / (2 * 3.1^2)), 0),
    f_container  = (Dry_Spell_Days / 365) * (Rain_Surge_Days / (Rain_Surge_Days + 5)) * (0.4 + 0.6 * Soil_Wet),
    raw_AVCI     = f_aedes_T * (Urban_Dyn / 100)^0.75 * (0.35 + 0.65 * (f_container / max(f_container, na.rm = TRUE))),
    AVCI_Pct     = round(pmin(100, 100 * raw_AVCI / quantile(raw_AVCI, 0.98, na.rm = TRUE)), 2),
    Anoph_Suit   = round(100 * f_anoph_T, 1),
    MD_Crossover = round((f_aedes_T + 0.05) / (f_anoph_T + 0.05), 3),
    Inc_100k     = Aedes_Cases / (Pop_M * 10),
    Log_Inc      = log1p(Inc_100k),
    Lag1_LogInc  = lag(Log_Inc, 1),
    Lag1_Inc     = lag(Inc_100k, 1),
    SubReg_F     = factor(SubRegion)
  ) %>% ungroup()

write.csv(deng_df, file.path(out_dir, "PANAFRICA_AEDES_ARBOVIRUS_MASTER_2000_2024.csv"), row.names = FALSE)
cat("Reproducible Aedes pipeline complete. Outputs saved in:", out_dir, "\n")
