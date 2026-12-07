################################################################################
# Obtain LST, NDVI, NDWI, and NMDI maps for the Boiling River
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date: September 24, 2026
#
# Description
# This script downloads landsat images for the dates you want, selectes the
# images with low cloud cover and creates a filled LST map
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("tidyverse", "janitor", "ggplot2", "cowplot", "ggspatial",
          "rnaturalearth", "sf", "terra", "tidyterra", "mapview",
          "ggmap", "giscoR", "elevatr", "ggnewscale", "rstac")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
usgs_stac <- stac("https://landsatlook.usgs.gov/stac-server/") # connect to server
ms_stac <- stac("https://planetarycomputer.microsoft.com/api/stac/v1") # connect to windows server
cdse_stac <- stac("https://stac.dataspace.copernicus.eu/v1")

## Load space ------------------------------------------------------------------
cache_dir <- "data/processed/landsat_scenes"
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

## GDAL settings for reading remote files --------------------------------------
setGDALconfig("GDAL_HTTP_MAX_RETRY", "5")
setGDALconfig("GDAL_HTTP_RETRY_DELAY", "3")
setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
setGDALconfig("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", ".TIF")

## Load functions --------------------------------------------------------------
### Get bands -----
get_b <- function(scene, band) {
  href <- scene$assets[[band]]$href
  if (is.null(href)) stop ("Asset '", band, "' not fund in ", scene$id)
  crop(rast(paste0("/vsicurl/", href)), utm_ext)
}

### Computes LST and other indices -----
compute <- function(scene, ndvi_s = 0.2, ndvi_v = 0.90) {
  blue    <- get_b(scene, "blue") * 0.0000275 - 0.2
  green   <- get_b(scene, "green") * 0.0000275 - 0.2
  red     <- get_b(scene, "red") * 0.0000275 - 0.2
  nir     <- get_b(scene, "nir08") * 0.0000275 - 0.2
  swir1   <- get_b(scene, "swir16") * 0.0000275 - 0.2
  thermal <- get_b(scene, "lwir11") * 0.00341802 + 149.0 - 273.15
  trad    <- get_b(scene, "trad")  * 0.001    # TOA radsceneance, W/(m2·sr·µm)
  urad    <- get_b(scene, "urad")  * 0.001    # upwellsceneng
  drad    <- get_b(scene, "drad")  * 0.001    # downwellsceneng
  atran   <- get_b(scene, "atran") * 0.0001   # transmscenettance
  qa      <- get_b(scene, "qa_pixel")
  
  # Indices
  ndvi    <- (nir - red) / (nir + red)
  evi     <- 2.5 * (nir - red) / (nir + 6 * red - 7.5 * blue + 1)
  ndmi    <- (nir - swir1) / (nir + swir1)
  ndwi    <- (green - nir) / (green + nir)
  mndwi   <- (green - swir1) / (green + swir1)
  
  # LST
  pv      <- clamp((ndvi - ndvi_s) / (ndvi_v - ndvi_s), 0, 1)^2
  emis    <- 0.99 * pv + 0.97 * (1 - pv)
  emis[ndvi < 0] <- 0.99
  emis[mndwi > 0] <- 0.99       # open water
  
  l_surf  <- (trad - urad - atran * (1 - emis) * drad) / (atran * emis)
  
  if (scene$properties$platform == "landsat-9") {
    K1 <- 799.0284; K2 <- 1329.2405
  } else {
    K1 <- 774.8853; K2 <- 1321.0789
  }
  
  lst <- K2 / log(K1 / l_surf + 1) - 273.15
  
  # oUT
  out <- c(lst, thermal, ndvi, evi, ndmi, ndwi, emis, atran)
  names(out) <- c("lst", "thermal", "ndvi", "evi", "ndmi", "ndwi", "emis", "atran")
  
  # One cloud mask for every layer
  bad <- app(qa, function(v) (bitwAnd(v, 2) > 0 | bitwAnd(v, 8) > 0 | bitwAnd(v, 16) >0) == TRUE)
  bad <- focal(bad, w = 7, fun = "max", na.rm = TRUE)
  out <- mask(out, bad, maskvalues = 1)
  
  time(out) <- rep(as.Date(substr(scene$properties$datetime, 1, 10)), nlyr(out))
  out
}

### Stack images
get_var <- function(v, images) {
  r <- rast(lapply(images, `[[`, v))
  names(r) <- vapply(images, function(s) as.character(time(s)[1]), character(1))
  r
}

### Processing images ----
processing_images <- function(images, min_n_median = 2, min_n_hot = 5) {
  
  ### Stacks 
  thermal_stack <- get_var("thermal", images)
  lst_stack     <- get_var("lst", images)
  ndvi_stack    <- get_var("ndvi", images)
  ndmi_stack    <- get_var("ndmi", images)
  ndwi_stack    <- get_var("ndwi", images)
  dates         <- names(lst_stack)
  
  ### USGS vs custom LST 
  lims <- range(c(minmax(thermal_stack), minmax(lst_stack)), na.rm = TRUE)
  cmp_stack <- c(thermal_stack, lst_stack)
  names(cmp_stack) <- c(paste0(dates, " | USGS"), paste0(dates, " | Custom"))
  
  sc_df <- do.call(rbind, lapply(dates, function(d) {
    x <- na.omit(data.frame(usgs = values(thermal_stack[[d]])[, 1],
                            cust = values(lst_stack[[d]])[, 1]))
    if (nrow(x) == 0) return(NULL)
    x$date <- d
    x
  }))
  
  sc_stats <- sc_df |>
    group_by(date) |>
    summarise(n = n(),
              bias  = mean(cust - usgs),
              rmsd  = sqrt(mean((cust - usgs)^2)),
              r2    = cor(cust, usgs)^2,
              slope = coef(lm(cust ~ usgs))[2],
              .groups = "drop") |>
    mutate(label = sprintf("n = %d\nbias = %.2f °C\nRMSD = %.2f °C\nR² = %.3f",
                           n, bias, rmsd, r2))
  
  ### Anomalies 
  scene_med <- global(lst_stack, fun = function(x) median(x, na.rm = TRUE))[, 1]
  names(scene_med) <- dates
  anom_stack <- lst_stack - scene_med
  
  ### Remove cold outliers 
  n_raw      <- sum(!is.na(anom_stack))
  pix_anom   <- median(anom_stack, na.rm = TRUE)
  anom_clean <- ifel(((pix_anom - anom_stack) > 3) & (n_raw >= 3), NA, anom_stack)
  n_valid    <- sum(!is.na(anom_clean))
  names(n_valid) <- "n_valid"
  
  ### Filled pixels 
  src_custom <- is.na(thermal_stack) & !is.na(lst_stack)
  names(src_custom) <- dates
  
  fill_tab <- data.frame(
    date       = dates,
    pct_usgs   = 100 * global(!is.na(thermal_stack), "mean")[, 1],
    pct_custom = 100 * global(!is.na(lst_stack), "mean")[, 1],
    pct_filled = 100 * global(src_custom, "mean")[, 1])
  
  pct_custom <- 100 * sum(src_custom) / sum(!is.na(lst_stack))
  names(pct_custom) <- "pct_custom"
  usgs_gap <- sum(src_custom) > 0
  names(usgs_gap) <- "USGS_gap"
  
  ### LST composites 
  lst_median <- median(anom_clean, na.rm = TRUE) + median(scene_med, na.rm = TRUE)
  lst_median[n_valid < min_n_median] <- NA
  names(lst_median) <- "LST"
  
  lst_hot <- app(anom_clean, \(x) quantile(x, 0.9, na.rm = TRUE)) +
    quantile(scene_med, 0.9, na.rm = TRUE)
  lst_hot[n_valid < min_n_hot] <- NA
  names(lst_hot) <- "LST_hot"
  
  ### Index composites 
  ndvi_final <- median(ndvi_stack, na.rm = TRUE); names(ndvi_final) <- "NDVI"
  ndmi_final <- median(ndmi_stack, na.rm = TRUE); names(ndmi_final) <- "NDMI"
  ndwi_final <- median(ndwi_stack, na.rm = TRUE); names(ndwi_final) <- "NDWI"
  
  ### Output
  list(
    stacks     = list(thermal = thermal_stack, lst = lst_stack, ndvi = ndvi_stack,
                      ndmi = ndmi_stack, ndwi = ndwi_stack, anom = anom_clean),
    composites = c(lst_median, lst_hot, ndvi_final, ndmi_final, ndwi_final),
    qc_maps    = c(n_valid, pct_custom, usgs_gap),
    cmp_stack  = cmp_stack,
    lims       = lims,
    sc_df      = sc_df,
    sc_stats   = sc_stats,
    fill_tab   = fill_tab,
    scene_med  = scene_med,
    layer_cor  = layerCor(anom_clean, "pearson", na.rm = TRUE))
}

### Plot LST QC -----------
plot_lst_qc <- function(res) {
  
  thermal <- res$stacks$thermal
  lst     <- res$stacks$lst
  dates   <- names(lst)
  
  # USGS vs custom maps
  p_maps <- ggplot() +
    geom_spatraster(data = res$cmp_stack) +
    facet_wrap(~lyr, ncol = 2, dir = "v") +
    scale_fill_viridis_c(option = "inferno", limits = res$lims,
                         na.value = "grey85", name = "LST (°C)") +
    labs(title = "USGS Collection 2 ST vs custom LST",
         subtitle = "Grey = no data (cloud mask or missing ASTER emissivity)") +
    coord_sf(expand = FALSE) +
    theme_bw() +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  
  # Overlapping pixels
  p_scatter <- ggplot(res$sc_df, aes(usgs, cust)) +
    geom_bin2d(bins = 60) +
    geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
    geom_text(data = res$sc_stats, aes(label = label), x = -Inf, y = Inf,
              hjust = -0.05, vjust = 1.1, size = 3, inherit.aes = FALSE) +
    facet_wrap(~date) +
    scale_fill_viridis_c(trans = "log10", name = "Pixels") +
    coord_equal(expand = FALSE) +
    labs(x = "USGS ST (°C)", y = "Custom LST (°C)",
         title = "Custom LST vs USGS ST on overlapping pixels") +
    theme_bw() +
    theme(panel.grid.minor = element_blank())
  
  # Difference maps (custom − USGS)
  diff_stack <- lst - thermal
  names(diff_stack) <- dates
  
  p_diff <- ggplot() +
    geom_spatraster(data = diff_stack) +
    facet_wrap(~lyr) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         midpoint = 0, limits = c(-2, 2), oob = scales::squish,
                         na.value = "grey85", name = "Custom − USGS (°C)") +
    labs(title = "Where the two products disagree") +
    coord_sf(expand = FALSE) +
    theme_bw() +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  
  # Pixels filled by custom LST
  src_custom <- is.na(thermal) & !is.na(lst)
  names(src_custom) <- dates
  
  p_filled <- ggplot() +
    geom_spatraster(data = src_custom * 1) +
    facet_wrap(~lyr) +
    scale_fill_gradient(low = "grey95", high = "darkorange",
                        na.value = "transparent", name = "Filled", breaks = c(0, 1),
                        labels = c("USGS had data", "Filled by custom")) +
    labs(title = "Pixels recovered by the custom LST") +
    coord_sf(expand = FALSE) +
    theme_bw() +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  
  list(maps = p_maps, scatter = p_scatter, diff = p_diff, filled = p_filled)
}

### Plot composites
plot_composite <- function(r, layer, name, option = "H") {
  ggplot() +
    geom_spatraster(data = r[[layer]]) +
    scale_fill_viridis_c(name = name, option = option, alpha = 0.9,
                         na.value = "transparent") +
    coord_sf(expand = FALSE) +
    theme_bw()
}

# PROCESSING ###################################################################
## Boiling river extension
# We know that the Boiling river area br_bbox is: 
#       xmin       ymin       xmax       ymax
#  -74.73766  -8.818379 -74.71314  -8.800398
stac_bbox <- c(-74.73766,  -8.818379, -74.71314,  -8.800398)

## Dates for searching
start_raw <- as.Date("2021-10-01")
end_raw   <- as.Date("2026-06-03")

rfc3339_datetime <- paste0(start_raw, "T00:00:00Z/", end_raw, "T23:59:59Z")

## Get Landsat query
landsat_query <- ms_stac |> 
  stac_search(
    collections = "landsat-c2-l2",
    bbox = stac_bbox,
    datetime = rfc3339_datetime) |>
  ext_query(platform %in% c("landsat-8", "landsat-9"),
            `landsat:collection_category` == "T1") |> 
  post_request()
print(landsat_query)

# Extract features from query
signed_items <- items_sign(landsat_query, sign_planetary_computer())
landsat_features <- signed_items$features

## Identify cloud cover
# Landsat_cloud_report
landsat_cloud_report <- data.frame(
  item_id     = sapply(landsat_features, function(x) x$id),
  date        = sapply(landsat_features, function(x) x$properties$datetime),
  cloud_cover = sapply(landsat_features, function(x) x$properties$`eo:cloud_cover`)
)

landsat_cloud_report <- landsat_cloud_report[order(landsat_cloud_report$cloud_cover), ]
print(landsat_cloud_report) 

## Keep only images with less than 90% cloud cover
landsat_cc_90 <- landsat_cloud_report |> 
  filter(cloud_cover < 90)

landsat_cc_90_names <- landsat_cloud_report |> 
  filter(cloud_cover < 90) |> 
  pull(item_id)

## Filter landsat features based on the names of landsat_cc_90
names(landsat_features) <- sapply(landsat_features, function(x) x$id)

best_scenes <- landsat_features[names(landsat_features) %in% landsat_cc_90_names]
best_scenes[[1]]

scene_meta <- tibble(
  scene_id     = sapply(best_scenes, \(s) s$id),
  date         = as.Date(substr(sapply(best_scenes, \(s) s$properties$datetime), 1, 10)),
  datetime_utc = ymd_hms(sapply(best_scenes, \(s) s$properties$datetime)),
  platform     = sapply(best_scenes, \(s) s$properties$platform),
  cloud_cover  = sapply(best_scenes, \(s) s$properties$`eo:cloud_cover`))

## ANALYSIS ######################################################################################
### Set utm extent ----
cached <- list.files(cache_dir, pattern = "\\.tif$", full.names = TRUE)
ref_r   <- if (length(cached) > 0) rast(cached[1]) else
  rast(paste0("/vsicurl/", best_scenes[[1]]$assets$red$href))
utm_ext <- project(ext(stac_bbox[c(1, 3, 2, 4)]), from = "EPSG:4326", to = crs(ref_r))

### Check NDVI thresholds for fractional vegetation cover. Update compute function if needed ----
# ndvi_s: 0.2 (Sobrino et al. 2004). No bare soil in the study area
#         (2nd percentile of clear-sky land NDVI >= 0.58 on every date).
# ndvi_v: 98th percentile of clear-sky, water-masked NDVI pooled across 37 scenes
#         (2022–2026). Checked 2026-10-15: per-scene p98 = 0.807–0.926, pooled = 0.900.
check_ndvi_thresholds <- FALSE   # set TRUE to re-estimate (e.g. new dates or bbox)

if (check_ndvi_thresholds == TRUE) {
  get_clear_ndvi <- function(scene) {
    red   <- get_b(scene, "red")    * 0.0000275 - 0.2
    nir   <- get_b(scene, "nir08")  * 0.0000275 - 0.2
    green <- get_b(scene, "green")  * 0.0000275 - 0.2
    swir1 <- get_b(scene, "swir16") * 0.0000275 - 0.2
    qa    <- get_b(scene, "qa_pixel")
    
    ndvi  <- (nir - red) / (nir + red)
    mndwi <- (green - swir1) / (green + swir1)
    
    bad <- app(qa, function(v) (bitwAnd(v, 2) > 0 | bitwAnd(v, 8) > 0 | bitwAnd(v, 16) > 0) == TRUE)
    bad <- focal(bad, w = 7, fun = "max", na.rm = TRUE)
    
    ndvi <- mask(ndvi, bad, maskvalues = 1)
    ndvi <- mask(ndvi, mndwi > 0, maskvalues = 1)   # drop river / open water
    ndvi[ndvi < 0] <- NA
    
    list(date      = as.Date(substr(scene$properties$datetime, 1, 10)),
         pct_clear = 100 * global(!is.na(ndvi), "mean")[[1]],
         vals      = values(ndvi, na.rm = TRUE)[, 1])
  }
  
  ndvi_clear <- lapply(best_scenes, function(s) {
    tryCatch(get_clear_ndvi(s), error = function(e) { message(s$id, ": ", conditionMessage(e)); NULL })
  })
  ndvi_clear <- Filter(Negate(is.null), ndvi_clear)
  ndvi_clear <- Filter(function(x) (x$pct_clear >= 50) == TRUE, ndvi_clear)
  
  # Per scene: are thresholds stable across dates?
  thr_by_scene <- do.call(rbind, lapply(ndvi_clear, function(x) {
    q <- quantile(x$vals, c(0.02, 0.98), na.rm = TRUE)
    data.frame(date = x$date, n = length(x$vals), p02 = q[1], p98 = q[2])
  }))
  print(thr_by_scene)
  
  # Pooled
  ndvi_pool <- unlist(lapply(ndvi_clear, `[[`, "vals"))
  print(quantile(ndvi_pool, c(0.02, 0.98), na.rm = TRUE))
  
  hist(ndvi_pool, breaks = 200, main = "Clear-sky land NDVI (pooled)", xlab = "NDVI")
  abline(v = quantile(ndvi_pool, c(0.02, 0.98)), col = "red", lty = 2)
  abline(v = c(0.2, 0.90), col = "blue", lty = 3)
}


### Get bands analysis through compute ----
recompute <- FALSE   # set TRUE to rebuild all cached scenes

if (recompute == TRUE) {
  unlink(list.files(cache_dir, pattern = "\\.tif$", full.names = TRUE))
}

bands_list <- lapply(best_scenes, function(s) {
  f <- file.path(cache_dir, paste0(s$id, ".tif"))
  if (file.exists(f)) return(rast(f))
  tryCatch({
    out <- compute(s)
    writeRaster(out, f, gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"), overwrite = TRUE)
    rast(f)
  }, error = function(e) { message(s$id, ": ", conditionMessage(e)); NULL })
})

bands_list <- Filter(Negate(is.null), bands_list)
length(bands_list)                                # how many scenes succeeded
sapply(bands_list, function(s) as.character(time(s)[1]))
plot(bands_list[[length(bands_list)]])

### Quality control ----
qc <- do.call(rbind, lapply(bands_list, function(s) {
  d <- na.omit(data.frame(usgs = values(s[["thermal"]])[, 1],
                          cust = values(s[["lst"]])[, 1]))
  data.frame(
    date       = time(s)[1],
    pct_clear  = 100 * global(!is.na(s[["lst"]]), "mean")[[1]],
    atran      = global(s[["atran"]], "mean", na.rm = TRUE)[[1]],
    n_overlap  = nrow(d),
    bias       = if (nrow(d) > 10) mean(d$cust - d$usgs) else NA,
    rmsd       = if (nrow(d) > 10) sqrt(mean((d$cust - d$usgs)^2)) else NA
  )
}))

qc

## Keep bands with pct_clear >= 50, atran > 0.4, and bias < 1C
keep_qc <- (qc$pct_clear >= 50 & qc$atran > 0.4 & (is.na(qc$bias) | abs(qc$bias) < 1)) == TRUE
good <- bands_list[keep_qc]
length(good)
plot(good[[7]])


## Processing images ----
### All images -----
all_names <- names(good)
all_meta <- scene_meta |> 
  filter(scene_id %in% all_names)

all_meta |> 
  count(month(date))

all_res <- processing_images(good)
summary(all_res$scene_med)

### Field period ------
field_imgs <- keep(good, str_detect(names(good), "202505|202506|202507"))
field_names <- names(field_imgs)

field_meta <- scene_meta |> 
  filter(scene_id %in% field_names)

field_res <- processing_images(field_imgs, min_n_hot = 3)
summary(field_res$scene_med)

# VISUALIZE ####################################################################
## Quality control -----
qc_all   <- plot_lst_qc(all_res)
qc_field <- plot_lst_qc(field_res)

qc_all$maps
qc_all$scatter
qc_all$diff
qc_all$filled

## Composite maps -----
plot(all_res$composites)
plot(field_res$composites)

plot_composite(all_res$composites,   "LST",     "LST median (°C)")
plot_composite(all_res$composites,   "LST_hot", "LST 90th pct (°C)")
plot_composite(field_res$composites, "LST",     "LST median, field period (°C)")
plot_composite(all_res$composites,   "NDVI",    "NDVI", option = "D")
plot_composite(all_res$composites,   "NDMI",    "NDMI", option = "D")
plot_composite(all_res$composites,   "NDWI",    "NDWI", option = "D")



# EXPORT #######################################################################
## Scene meta
write_csv(scene_meta, file.path(cache_dir, "full_scene_metadata.csv"))
write_csv(all_meta, file.path(cache_dir, "all_good_scene_metadata.csv"))
write_csv(field_meta, file.path(cache_dir, "field_good_scene_metadata.csv"))

## Raster
period <- paste0(format(start_raw, "%Y"), "-", format(end_raw, "%Y"))
writeRaster(all_res$composites, paste0("data/processed/composites_utm_", period, ".tif"), overwrite = TRUE)

writeRaster(field_res$composites, "data/processed/composites_utm_field_2025.tif", overwrite = TRUE)

