################################################################################
# TOMST TMS-4 LOGGERS DATA PROCESSING
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date: September 24, 2026
#
# Description
# This script process the data obtained from TOMST TMS-4 loggers deployed in the
# Boiling River from October 2021 to June 2026
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("terra", "sf", "dplyr", "tidyverse", "janitor", "ggplot2",
          "myClim", "suncalc", "rstatix", "zoo", "lubridate", "hms")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
all_tms_files <- list.files(path = "data/raw/tomst",
                            pattern = "^data_.*\\.csv$",
                            recursive = TRUE,
                            full.names = TRUE)

tms_raw <- mc_read_files(all_tms_files,
                           dataformat_name = "TOMST",
                           silent = FALSE)


locations_tms <- read_csv("data/raw/tomst/locations_tmst_boiling_river.csv")  |> 
  mutate(
    logger_id = case_when(
      locality_id == 94223056 ~ "TMS_01",
      locality_id == 94223063 ~ "TMS_02",
      locality_id == 94223052 ~ "TMS_03",
      locality_id == 94223053 ~ "TMS_04",
      locality_id == 94223065 ~ "TMS_05",
      locality_id == 94223062 ~ "TMS_06",
      locality_id == 94223058 ~ "TMS_07",
      locality_id == 94223064 ~ "TMS_08",
      locality_id == 94223059 ~ "TMS_09",
      locality_id == 94223060 ~ "TMS_10",
      locality_id == 94223061 ~ "TMS_11",
      locality_id == 94223054 ~ "TMS_12",
      locality_id == 94223055 ~ "TMS_13",
      locality_id == 91241421 ~ "TMS_14",
      locality_id == 91241422 ~ "TMS_15",
      locality_id == 91241423 ~ "TMS_16",
      locality_id == 91241424 ~ "TMS_17",
      locality_id == 91241426 ~ "TMS_18",
      locality_id == 91241428 ~ "TMS_19",
      locality_id == 91241429 ~ "TMS_20",
      locality_id == 91241432 ~ "TMS_21",
      locality_id == 94223051 ~ "TMS_22",
      locality_id == 94223057 ~ "TMS_23",
      locality_id == 95641709 ~ "TMS_24",
      locality_id == 95641711 ~ "TMS_25",
      locality_id == 95641713 ~ "TMS_26",
      locality_id == 95641714 ~ "TMS_27",
      locality_id == 95641721 ~ "TMS_28",
      locality_id == 95641722 ~ "TMS_29",
      locality_id == 95641723 ~ "TMS_30",
      locality_id == 95641724 ~ "TMS_31",
      locality_id == 95641725 ~ "TMS_32",
      TRUE ~ NA
    ), .after = locality_id) |> 
  rename(proyect_height = height) |> 
  relocate(proyect_height, .after = logger_id) |> 
  select(-starts_with("..."))

### Rios Peru ----
waterways <- st_read("data/raw/hotosm_per_waterways_lines_shp/hotosm_per_waterways_lines_shp.shp") 

## Load functions --------------------------------------------------------------
### Assign season ------
assign_season <- function(month) if_else(month %in% 5:10, "dry", "wet")

### QC: group consecutive flagged days into runs -----
flag_runs <- function(df, flag_col, min_days) {
  df |> 
    arrange(logger_id, sensor_name, date) |> 
    mutate(flag    = coalesce(.data[[flag_col]], FALSE),
           new_run = flag != lag(flag, default = FALSE) |
             as.numeric(date - lag(date, default = first(date))) > 1,
           run_id  = cumsum(new_run),
           .by = c(logger_id, sensor_name)) |> 
    filter(flag == TRUE) |> 
    summarise(start = min(date), end = max(date), n_days = n(),
              .by = c(logger_id, sensor_name, run_id)) |> 
    filter(n_days >= min_days) |> 
    select(-run_id)
}

### QC: plot a candidate period against the network -----
plot_qc_period <- function(qc_daily, logger, sensor, start, end, pad_days = 30) {
  d   <- qc_daily |> filter(sensor_name == sensor,
                            between(date, as_date(start) - pad_days, as_date(end) + pad_days))
  net <- d |> summarise(tmax = median(tmax), tmin = median(tmin), .by = date)
  lg  <- d |> filter(logger_id == logger)
  
  ggplot() +
    annotate("rect", xmin = as_date(start), xmax = as_date(end),
             ymin = -Inf, ymax = Inf, fill = "red", alpha = 0.12) +
    geom_line(data = net, aes(date, tmax), colour = "grey50") +
    geom_line(data = net, aes(date, tmin), colour = "grey50", linetype = "dashed") +
    geom_line(data = lg,  aes(date, tmax), colour = "red") +
    geom_line(data = lg,  aes(date, tmin), colour = "blue") +
    labs(title = paste(logger, sensor, start, "to", end),
         subtitle = "Coloured = logger; grey = network median (solid Tmax, dashed Tmin)",
         x = NULL, y = "Daily temperature (°C)") +
    theme_bw()
}

# PROCESSING ###################################################################
## Check dataset first ----
tms_raw

## VWC ----
tms_calc <- mc_calc_vwc(tms_raw, soiltype = "loamy sand B")

print(n = 20, tms_calc, width = 200)

## Join locations table to the tms tibble ----
tms_tibble <- as_tibble(mc_reshape_long(tms_calc)) |> 
  mutate(locality_id = as.numeric(locality_id)) |> 
  left_join(locations_tms |> 
              dplyr::select(locality_id, logger_id, proyect_height, longitude, latitude), by = join_by(locality_id)) |> 
  mutate(
    datetime = with_tz(datetime, "America/Lima"),
    year = year(datetime),
    month = month(datetime),
    day = day(datetime),
    date = as_date(datetime),
    time = as_hms(datetime),
    hour = hour(datetime),
    minute = minute(datetime),
    sensor_description = case_when(
      sensor_name == "TMS_T1" ~ "Soil temperature (°C)",
      sensor_name == "TMS_T2" ~ "Air temperature (°C, 2 cm)",
      sensor_name == "TMS_T3" ~ "Air temperature (°C, 15 cm)",
      sensor_name == "VWC_moisture" ~ "Volumetric Water Content (proportion)",
      sensor_name == "Thermo_T" ~ "Air temperature (°C)",
      TRUE ~ sensor_name),
    proyect_height = case_when(
      sensor_name == "TMS_T1" ~ -6,
      sensor_name == "TMS_T2" ~ 2,
      sensor_name == "TMS_T3" ~ 15,
      sensor_name == "VWC_moisture" ~ -15,
      sensor_name == "TMS_moist" ~ -15,
      TRUE ~ proyect_height
    )
  )

tms_tibble |> filter(is.na(logger_id) == TRUE) |> distinct(locality_id)

tms_tibble <- tms_tibble |> filter(locality_id != 95641730)

## Find day and night times ------------
sun_lookup <- tms_tibble |> 
  select(date, latitude, longitude) |> 
  rename(
    lat = latitude,
    lon = longitude) |> 
  distinct()


sun_times <- getSunlightTimes(data = sun_lookup, keep = c("sunrise", "sunset"), tz = "America/Lima")

## Join the tms tibble with the day and night times ----
tms_tibble_f <- tms_tibble |> 
  left_join(sun_times, by = join_by(date == date, latitude == lat, longitude == lon)) |> 
  mutate(
    period = if_else(datetime >= sunrise & datetime <= sunset, "day", "night"), .after = minute)


## Check installation date ------
daily_bc <- tms_tibble_f |> 
  group_by(locality_id, logger_id, sensor_name, sensor_description, date) |> 
  summarise(
    tmean = mean(value, na.rm = TRUE),
    tsd   = sd(value, na.rm = TRUE),
    tmin  = min(value, na.rm = TRUE),
    tmax  = max(value, na.rm = TRUE),
    n     = sum(!is.na(value)), .groups = "drop") |> 
  mutate(
    dtr   = tmax - tmin,
    year  = year(date),
    month = month(date),
    complete = n >= 0.9 * max(n), .by = c(locality_id, logger_id, sensor_name)) |> 
  filter(complete == TRUE)

window_days   <- 15
dtr_threshold <- 2
install_detect <- daily_bc |> 
  filter(sensor_name %in% c("TMS_T3", "Thermo_T")) |> 
  arrange(logger_id, date) |> 
  group_by(locality_id, logger_id) |> 
  mutate(dtr_roll = rollmedian(dtr, k = window_days, fill = NA, align = "left"),
         deployed = dtr_roll > dtr_threshold) |> 
  summarise(install_date = min(date[deployed == TRUE], na.rm = TRUE),
            first_date   = min(date),
            .groups = "drop") |> 
  mutate(
    install_date = if_else(is.infinite(install_date), NA, install_date),
    days_trimmed = as.numeric(install_date - first_date))

install_detect |> arrange(desc(days_trimmed))


## Clean table ----------
buffer_days <- c(TMS_T1 = 3, TMS_T2 = 60, TMS_T3 = 3,
                 TMS_moist = 3, VWC_moisture = 3, Thermo_T = 3)

tms_clean <- tms_tibble_f |> 
  left_join(install_detect |> select(locality_id, logger_id, install_date),
            by = c("locality_id", "logger_id")) |> 
  mutate(buffer = coalesce(unname(buffer_days[sensor_name]), 3)) |> 
  filter(is.na(install_date) | date >= install_date + buffer) |>  
  select(-install_date, -buffer)


## Detect suspect sensor periods ----
# Flags three problems seen in this network:
#   exclude         : daily range bleow the senstor threshold for >= 5 days while the 
#                  network is not flat (dead, covered sensor)    
#   offset_shift : logger's Tmax anomaly vs network departures from its usual seasonal 
#                  offset for >= 30 days (radiation exposure, relocation)
#   spike        : single-day Tmax > threshold above both its own 15-day median and the
#                  network (handling during field visits)
qc_thresholds <- tribble(
  ~sensor_name, ~flat_dtr, ~shift_c, ~spike_c,
  "TMS_T1",     0.2,       2,        NA,      
  "TMS_T2",     2,         3,        10,
  "TMS_T3",     2,         3,        10)

qc_sensors <- qc_thresholds$sensor_name

qc_daily <- tms_clean |> 
  filter(sensor_name %in% qc_sensors) |> 
  summarise(tmax = max(value, na.rm = TRUE),
            tmin = min(value, na.rm = TRUE),
            n    = sum(!is.na(value)),
            .by = c(logger_id, sensor_name, date)) |> 
  filter(n >= 0.9 * max(n), .by = c(logger_id, sensor_name)) |> 
  mutate(season = assign_season(month(date)),
         dtr = tmax - tmin) |> 
  mutate(net_tmax = median(tmax), 
         net_dtr = median(dtr), 
         n_net = n(), .by = c(sensor_name, date)) |>  
  mutate(anom = if_else(n_net >= 5, tmax - net_tmax, NA_real_)) |> 
  arrange(logger_id, sensor_name, date) |> 
  mutate(anom_roll = zoo::rollapply(anom, 31, median, na.rm = TRUE, fill = NA, align = "center"),
         tmax_roll = zoo::rollapply(tmax, 15, median, na.rm = TRUE, fill = NA, align = "center"),
         .by = c(logger_id, sensor_name)) |> 
  mutate(baseline = median(anom, na.rm = TRUE), .by = c(logger_id, sensor_name, season)) |> 
  left_join(qc_thresholds, by = "sensor_name") |> 
  mutate(flat = dtr < flat_dtr & net_dtr >= 2 * flat_dtr,
         shift = abs(anom_roll - baseline) > shift_c,
         spike = !is.na(spike_c) & (tmax - tmax_roll) > spike_c & anom > spike_c)

### All candidates
qc_candidates <- bind_rows(
  flag_runs(qc_daily, "flat",   5)  |> mutate(type = "flat"),
  flag_runs(qc_daily, "shift",  30) |> mutate(type = "offset_shift"),
  flag_runs(qc_daily, "spike",  1)  |> mutate(type = "spike")) |> 
  arrange(logger_id, sensor_name, start)

qc_candidates |> count(sensor_name, type)
qc_candidates |> print(n = 100)

## Curated exclusions: confirmed by visual review ----
exclusions_file <- "data/raw/tomst/tms_exclusions.csv"

if (file.exists(exclusions_file) == FALSE) {
  tribble(
    ~logger_id, ~sensor_name, ~start,       ~end,         ~reason,
    "TMS_22",   "TMS_T3",     "2021-01-01", "2022-10-15", "~6 °C step drop in daily Tmax mid-Oct 2022, minima unchanged; neighbours show no break; radiative exposure",
    "TMS_22",   "TMS_T2",     "2021-01-01", "2022-10-15", "Same period as T3; offset_shift flagged in both air sensors",
    "TMS_23",   "all",        "2022-05-24", "2022-10-09", "All sensors flat 3 Jul–5 Oct 2022; 47.6 °C spike on 8 Oct at repair; malfunction",
    "TMS_11",   "TMS_T2",     "2021-01-01", "2022-10-13", "T2 daily range dampened close to soil range until Oct 2022 field visit; sensor buried") |> 
    write_csv(exclusions_file)
}

## Apply confirmed exclusions ----
exclusions <- read_csv(exclusions_file, col_types = cols(.default = "c")) |> 
  mutate(across(c(start, end), \(x) as_datetime(x, tz = "America/Lima")))

excluded_rows <- tms_clean |> 
  select(logger_id, sensor_name, datetime) |> 
  mutate(row_id = row_number()) |> 
  inner_join(exclusions, by = "logger_id", suffix = c("", "_excl"),
             relationship = "many-to-many") |> 
  filter((sensor_name_excl == "all" | sensor_name_excl == sensor_name) == TRUE,
         datetime >= start, datetime < end) |> 
  distinct(row_id, logger_id, sensor_name)

excluded_rows |> count(logger_id, sensor_name)    # what was removed

tms_clean_f <- tms_clean |> 
  mutate(row_id = row_number()) |> 
  anti_join(excluded_rows |> select(row_id), by = "row_id") |> 
  select(-row_id)


## Time range for all sensors ----------
time_range <- tms_clean_f |> 
  group_by(locality_id, logger_id, longitude, latitude) |> 
  summarize(
    start_date = min (datetime, na.rm = TRUE),
    end_date = max(datetime, na.rm = TRUE), .groups = "drop")

## Daily, monthly and annual values ------
### Daily values with completeness ----------------
daily <- tms_clean_f |> 
  group_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude, date) |> 
  summarise(
    tmean = mean(value, na.rm = TRUE),
    tsd   = sd(value, na.rm = TRUE),
    tmin  = min(value, na.rm = TRUE),
    tmax  = max(value, na.rm = TRUE),
    n     = sum(!is.na(value)), .groups = "drop") |> 
  mutate(
    dtr   = tmax - tmin,
    year  = year(date),
    month = month(date),
    complete = n >= 0.9 * max(n), .by = c(locality_id, logger_id, sensor_name)) |> 
  filter(complete == TRUE)


doy <- daily |> 
  mutate(doy = yday(date) - (leap_year(date) & yday(date) >= 60)) |> 
  group_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude, doy) |> 
  summarise(
    doy_tmean = mean(tmean), 
    doy_tsd   = mean(tsd),
    doy_tmin  = mean(tmin), 
    doy_tmax  = mean(tmax), .groups = "drop")

### Monthly values (>= 20 valid days) -----
monthly <- daily |> 
  group_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude, year, month) |> 
  summarise(
    tmean = mean(tmean),
    tsd   = mean(tsd),
    tmin  = mean(tmin),
    tmax  = mean(tmax),
    dtr   = mean(dtr),
    n_days = n(), .groups = "drop") |> 
  filter(n_days >= 20)

moy <- monthly |> 
  group_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude, month) |> 
  summarise(
    moy_tmean   = mean(tmean),
    moy_tsd     = mean(tsd),
    moy_tsd_y   = sd(tmean),     # between-year SD of the mean
    moy_tmin    = mean(tmin),
    moy_tmin_sd = sd(tmin),      # between-year SD of Tmin
    moy_tmax    = mean(tmax),
    moy_tmax_sd = sd(tmax),      # between-year SD of Tmax
    moy_dtr     = mean(dtr),
    n_years     = n(), .groups = "drop")

### Annual values (all 12 months) -----
annual <- monthly |> 
  group_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude, year) |> 
  summarise(
    mat      = mean(tmean),
    tmax_avg = mean(tmax),
    tmin_avg = mean(tmin),
    dtr      = mean(dtr),
    t_range  = max(tmax) - min(tmin),
    n_months = n(),
    .groups  = "drop") |> 
  filter(n_months == 12)

extremes <- daily |>
  semi_join(annual, by = join_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude, year)) |>
  group_by(locality_id, logger_id, sensor_name, longitude, latitude, year) |>
  summarise(
    tmax_p95 = quantile(tmax, 0.95),
    tmax_p99 = quantile(tmax, 0.99), .groups = "drop")

annual <- left_join(annual, extremes, by =  join_by(locality_id, logger_id, sensor_name, longitude, latitude, year))

#### logger_summary_annual -----
logger_summary_annual <- annual |>
  group_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude) |>
  summarise(across(c(mat, tmax_avg, tmin_avg, dtr, t_range, tmax_p95, tmax_p99),
                   list(mean = mean, sd = sd)),
            n_years = n(),
            years   = paste(year, collapse = ", "), .groups = "drop")

## Climatologies --------------
### Daily logger-weighted climatology -------------------
doy_climatology <- doy |>
  group_by(sensor_name, sensor_description, doy) |>
  summarise(
    tmean   = mean(doy_tmean),
    tsd     = mean(doy_tsd),                  
    tmin    = mean(doy_tmin),
    tmax    = mean(doy_tmax), .groups = "drop")

### Monthly logger-weighted climatology -----------
moy_climatology <- moy |>
  mutate(doy = yday(make_date(2023, month, 15))) |> 
  group_by(sensor_name, sensor_description, month, doy) |>
  summarise(
    tmean    = mean(moy_tmean),
    tsd      = mean(moy_tsd), 
    tsd_log  = sd(moy_tmean),  # microsite variability
    tsd_y    = mean(moy_tsd_y, na.rm = TRUE),
    n_logger = n(), .groups = "drop") |>
  mutate(
    tse_log = tsd_log / sqrt(n_logger),
    extreme = case_when(
      sensor_name %in% c("Thermo_T", "TMS_T1", "TMS_T2", "TMS_T3") & tmean == max(tmean) ~ "Hottest",
      sensor_name %in% c("Thermo_T", "TMS_T1", "TMS_T2", "TMS_T3") & tmean == min(tmean) ~ "Coldest",
      sensor_name == "VWC_moisture" & tmean == max(tmean) ~ "Wettest",
      sensor_name == "VWC_moisture" & tmean == min(tmean) ~ "Driest",
      TRUE ~ NA_character_),
    .by = c(sensor_name, sensor_description))

## Composite table ------
### Extreme Tmax from valid daily data within valid years ----
wtd_quantile <- function(x, w, p) {
  o <- order(x)
  x <- x[o]
  w <- cumsum(w[o]) / sum(w)
  x[which(w >= p)[1]]
}

extremes_composite <- daily |> 
  semi_join(monthly, by = join_by(locality_id, logger_id, sensor_name, longitude, latitude, year, month)) |> 
  mutate(w = 1 / n(), .by = c(locality_id, logger_id, sensor_name, longitude, latitude, month)) |> 
  summarise(
    tmax_p95 = wtd_quantile(tmax, w, 0.95),
    tmax_p99 = wtd_quantile(tmax, w, 0.99),
    .by = c(locality_id, logger_id, sensor_name, longitude, latitude))

### Warmest/Driest month ------
warm_month <- moy |> 
  filter(sensor_name %in% c("TMS_T1", "TMS_T2", "TMS_T3")) |> 
  slice_max(moy_tmax, n = 1, by = c(logger_id, sensor_name)) |> 
  select(logger_id, sensor_name, tmax_warm = moy_tmax, warm_month = month)

count(warm_month, sensor_name, warm_month)
count(warm_month, warm_month)

dry_month <- moy |> 
  filter(sensor_name %in% "VWC_moisture") |> 
  slice_min(moy_tmean, n = 1, by = c(logger_id, sensor_name)) |> 
  select(logger_id, sensor_name, vwc_dry = moy_tmean, dry_month = month)

count(dry_month, sensor_name, dry_month)

peak_month <- moy |> 
  filter(sensor_name %in% c("TMS_T1", "TMS_T2", "TMS_T3", "VWC_moisture")) |> 
  summarise(tmax  = mean(moy_tmax),
            tmean = mean(moy_tmean), .by = c(sensor_name, month)) |> 
  mutate(score = if_else(sensor_name == "VWC_moisture", -tmean, tmax)) |>  # hottest / driest
  slice_max(score, n = 1, by = sensor_name) |> 
  select(sensor_name, peak_month = month)

peak_month  # check: T1 = 10, T2/T3 = 9, VWC = 9

peak_values <- moy |> 
  inner_join(peak_month, by = join_by(sensor_name, month == peak_month)) |> 
  mutate(peak_value = if_else(sensor_name == "VWC_moisture", moy_tmean, moy_tmax)) |> 
  select(logger_id, sensor_name, peak_month = month, peak_value)


### Seasons mean ----
#### Determine change in VWC 
moy_climatology |> 
  filter(sensor_name == "VWC_moisture") |> 
  select(month, tmean, tsd_log) |> 
  mutate(vs_annual = tmean - mean(tmean))

moy_climatology |> 
  filter(sensor_name == "TMS_T3") |> 
  select(month, tmean, tsd_log) |> 
  mutate(vs_annual = tmean - mean(tmean))

season_mean <- moy |> 
  mutate(season = assign_season(month)) |> 
  summarise(tmean    = mean(moy_tmean),
            tmax     = mean(moy_tmax),
            tmin     = mean(moy_tmin),
            n_months = n(),
            .by = c(logger_id, sensor_name, season))

season_wide <- season_mean |> 
  pivot_wider(id_cols = c(logger_id, sensor_name),
              names_from = season,
              values_from = c(tmean, tmax, tmin),
              names_glue = "{.value}_{season}")

### Field period, climatological (all years) ----
field_months <- 5:7
field_clim <- moy |> 
  filter(month %in% field_months) |> 
  summarise(tmean_field = mean(moy_tmean),
            tmax_field  = mean(moy_tmax),
            tmin_field  = mean(moy_tmin),
            n_months_field = n(),
            .by = c(logger_id, sensor_name))

### Field period, 2025 only ----
field_2025 <- monthly |> 
  filter(year == 2025, month %in% field_months) |> 
  summarise(tmean_field_2025 = mean(tmean),
            tmax_field_2025  = mean(tmax),
            tmin_field_2025  = mean(tmin),
            n_months_2025 = n(),
            .by = c(logger_id, sensor_name))


### Distance to the boiling river -----
#### Boiling river
#### Study area grid (Landsat grid: UTM 18N, negative northings, 30 m)
field_ext  <- ext(528855, 531555, -974775, -972795)
field_grid <- rast(field_ext, resolution = 30, crs = "EPSG:32618")

#### Extract Boiling river
boiling_river <- waterways |> 
  filter(grepl("shanay|timpishka|boiling", name, ignore.case = TRUE))

#### Crop boiling river
boiling_river_crop <- boiling_river |> 
  st_transform(crs(field_grid)) |> 
  vect() |> 
  crop(field_ext) |> 
  st_as_sf()

boiling_river_crop_clean <- boiling_river_crop[1,] # 2 features are exact OSM duplicates (way + relation)

### Tms unique 
tms_location <- tms_clean_f |> 
  filter(sensor_name %in% "TMS_T3") |> 
  distinct(locality_id, logger_id, longitude, latitude)

tms_location_utm <- tms_location |> 
  st_as_sf(coords = c("longitude" , "latitude"),  crs = 4326) |> 
  st_transform(crs(field_grid))


tms_distance <- st_distance(tms_location_utm, boiling_river_crop_clean) |> 
  as_tibble() |> 
  setNames("river_distance") |> 
  mutate(logger_id = tms_location_utm$logger_id,
         river_distance = as.numeric(river_distance))

### Daytime/Nightime -------
## daily
daily_period <- tms_clean_f |>
  filter(!is.na(period)) |>
  semi_join(daily, by = join_by(locality_id, logger_id, sensor_name, date)) |>
  summarise(
    tmean = mean(value, na.rm = TRUE),
    tmin  = min(value,  na.rm = TRUE),
    tmax  = max(value,  na.rm = TRUE),
    n     = sum(!is.na(value)),
    .by = c(locality_id, logger_id, sensor_name, sensor_description,
            longitude, latitude, period, date)) |>
  mutate(year  = year(date),
         month = month(date))

## monthly
monthly_period <- daily_period |>
  summarise(
    tmean  = mean(tmean),
    tmin   = mean(tmin),
    tmax   = mean(tmax),
    n_days = n(),
    .by = c(locality_id, logger_id, sensor_name, sensor_description,
            longitude, latitude, period, year, month)) |>
  filter(n_days >= 20)

## moy
moy_period <- monthly_period |>
  summarise(
    moy_tmean = mean(tmean),
    moy_tmin  = mean(tmin),
    moy_tmax  = mean(tmax),
    n_years   = n(),
    .by = c(locality_id, logger_id, sensor_name, sensor_description,
            longitude, latitude, period, month))

### Period wide ----
period_wide <- moy_period |>
  summarise(
    tmean     = mean(moy_tmean),
    tmax      = mean(moy_tmax),
    tmin      = mean(moy_tmin),
    n_months  = n(),
    .by = c(logger_id, sensor_name, period)) |>
  filter(n_months == 12) |>
  pivot_wider(id_cols = c(logger_id, sensor_name),
              names_from = period,
              values_from = c(tmean, tmax, tmin),
              names_glue = "{.value}_{period}")

### COMPOSITE TABLE -----
logger_summary_composite <- moy |> 
  group_by(locality_id, logger_id, sensor_name, sensor_description, longitude, latitude) |> 
  summarise(
    mat         = mean(moy_tmean),
    tmax_avg    = mean(moy_tmax),
    tmin_avg    = mean(moy_tmin),
    dtr         = mean(moy_dtr),
    t_range     = max(moy_tmax) - min(moy_tmin),
    n_months    = n(),
    min_years   = min(n_years),       # weakest-covered month
    max_years   = max(n_years),
    .groups = "drop") |> 
  filter(n_months == 12) |> 
  left_join(extremes_composite, by = join_by(locality_id, logger_id, sensor_name, longitude, latitude))

logger_summary_composite_f <- logger_summary_composite |> 
  left_join(peak_values, by = join_by(logger_id, sensor_name)) |> 
  left_join(season_wide, by = join_by(logger_id, sensor_name)) |> 
  left_join(field_clim, by = join_by(logger_id, sensor_name)) |> 
  left_join(field_2025, by = join_by(logger_id, sensor_name)) |> 
  left_join(period_wide, by = join_by(logger_id, sensor_name)) |>  
  left_join(tms_distance, by = join_by(logger_id))

# ANALYSIS ######################################################################
## Not needed here

# VISUALIZE #####################################################################
## Check plots ----
### Check daily to corroborate installation date -----
daily_bc |> 
  filter(sensor_name == "TMS_T3") |> 
  left_join(install_detect, by = join_by(locality_id, logger_id)) |> 
  ggplot(aes(date, dtr)) +
  geom_line(linewidth = 0.3) +
  geom_vline(aes(xintercept = install_date), colour = "red") +
  facet_wrap(~ logger_id, scales = "free_x") +
  labs(x = NULL, y = "Daily DTR (°C)")

daily |> 
  filter(sensor_name == "TMS_T3") |> 
  left_join(install_detect, by = join_by(locality_id, logger_id)) |> 
  ggplot(aes(date, dtr)) +
  geom_line(linewidth = 0.3) +
  geom_vline(aes(xintercept = install_date), colour = "red") +
  facet_wrap(~ logger_id, scales = "free_x") +
  labs(x = NULL, y = "Daily DTR (°C)")

### Check monthly after filtering installation date -----
monthly |> 
  # filter(sensor_name %in% c("TMS_T3", "Thermo_T")) |> 
  # filter(sensor_name %in% c("TMS_T3")) |>
  filter(sensor_name %in% c("Thermo_T")) |>
  mutate(date = make_date(year, month, 15)) |> 
  pivot_longer(c(tmax, tmin), names_to = "var", values_to = "temp") |> 
  ggplot(aes(date, temp, colour = var)) +
  geom_line() +
  geom_point(size = 1) +
  geom_vline(xintercept = as.Date("2024-01-01"), linetype = "dashed") +
  facet_wrap(~ logger_id, scales = "free_y", ncol = 4) +
  labs(x = NULL, y = "Monthly mean of daily T (°C)", colour = NULL)

# EXPORT ########################################################################
## Data -----
write_csv(tms_clean_f, "data/processed/tms/tms_clean_f.csv")
write_rds(tms_clean_f, "data/processed/tms/tms_clean_f.rds")
write_rds(daily, "data/processed/tms/daily.rds")
write_rds(doy, "data/processed/tms/doy.rds")
write_rds(doy_climatology, "data/processed/tms/doy_climatology.rds")
write_rds(monthly, "data/processed/tms/monthly.rds")
write_rds(moy, "data/processed/tms/moy.rds")
write_rds(moy_climatology, "data/processed/tms/moy_climatology.rds")
write_rds(annual, "data/processed/tms/annual.rds")
write_rds(daily_period,   "data/processed/tms/daily_period.rds")
write_rds(monthly_period, "data/processed/tms/monthly_period.rds")
write_rds(moy_period,     "data/processed/tms/moy_period.rds")
write_csv(period_wide,    "data/processed/tms/period_wide.csv")
write_rds(logger_summary_composite_f, "data/processed/tms/logger_summary_composite_f.rds")
write_csv(logger_summary_composite_f, "data/processed/tms/logger_summary_composite_f.csv")
write_rds(install_detect,     "data/processed/tms/install_detect.rds")  

## Draft exclusions for review (never overwrites the curated file) ----
qc_candidates |> 
  transmute(logger_id, sensor_name, start, end = end + 1,     # end is exclusive
            type, n_days, confirmed = NA, reason = NA_character_) |> 
  write_csv("data/processed/tms/tms_exclusions_DRAFT.csv")


