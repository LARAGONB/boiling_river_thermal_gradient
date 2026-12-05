################################################################################
# MAT INTERPOLATION USING LST
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# Date: November 3, 2026
#
# Description
# This code uses Landsat satellite imagery and TOMST TMS-4 loggers data to
# interpolate below-canopy air temperature across the Boiling River study area
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("tidyverse", "sf", "terra", "tidyterra", "spdep",
          "ggspatial", "ggrepel", "flextable", "patchwork")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
### Landsat imagery
composite_all <- rast("data/processed/composites_utm_2021-2026.tif")
lst_utm <- composite_all$LST
lst_hot_utm <- composite_all$LST_hot

composite_field <- rast("data/processed/composites_utm_field_2025.tif")
lst_field_utm <- composite_field$LST
lst_hot_field_utm <- composite_field$LST_hot

### TOMST TMS-4 Loggers
# tms_clean_f <- read_rds("data/processed/tms_clean_f.rds")
logger_summary_composite_f <- read_rds("data/processed/tms/logger_summary_composite_f.rds")
install_detect <- read_rds("data/processed/tms/install_detect.rds")
daily          <- read_rds("data/processed/tms/daily.rds")
moy            <- read_rds("data/processed/tms/moy.rds")

## Load functions --------------------------------------------------------------
### Assign season 
assign_season <- function(month) if_else(month %in% 5:10, "dry", "wet")

### LOO cross-validation: RMSE and predictive R2 ----
loo_cv <- function(df, response) {
  df <- df[!is.na(df[[response]]) & !is.na(df$lst), ]
  f  <- reformulate("lst", response = response)
  err <- sapply(seq_len(nrow(df)), \(i) {
    fit <- lm(f, data = df[-i, ])
    predict(fit, df[i, ]) - df[[response]][i]
  })
  y <- df[[response]]
  c(loo_rmse = sqrt(mean(err^2)),
    pred_r2  = 1 - sum(err^2) / sum((y - mean(y))^2))
}

### Fit LST models for any response ----
fit_lst_models <- function(data, response, sensor) {
  f <- reformulate("lst", response = response)
  data |> 
    filter(sensor_name == sensor) |> 
    pivot_longer(cols = starts_with("lst"), names_to = "lst_type", values_to = "lst") |> 
    nest(.by = lst_type) |> 
    mutate(
      model         = map(data, \(df) lm(f, data = df)),
      summary       = map(model, summary),
      anova         = map(model, anova),
      fstatistic    = map_dbl(anova, \(a) a$`F value`[[1]]),
      df            = map_chr(anova, \(a) paste(a$Df[[1]], "-", a$Df[[2]])),
      pvalue        = map_dbl(anova, \(a) a$`Pr(>F)`[[1]]),
      adj.r.squared = map_dbl(summary, \(s) s$adj.r.squared),
      intercept     = map_dbl(model, \(m) coef(m)[["(Intercept)"]]),
      slope         = map_dbl(model, \(m) coef(m)[["lst"]]),
      loo           = map(data, \(df) loo_cv(df, .env$response)),
      loo_rmse      = map_dbl(loo, "loo_rmse"),
      pred_r2       = map_dbl(loo, "pred_r2"),
      response      = .env$response,
      n_loggers = map_int(model, nobs))
}

### Focal mean -----
focal_mean <- function(r, d) {
  w <- focalMat(r, d = d, type = "circle")
  s <- focal(r,          w = w, fun = sum, na.rm = TRUE)
  n <- focal(!is.na(r),  w = w, fun = sum, na.rm = TRUE)
  out <- s / n
  names(out) <- "lst"
  out
}

### Mask to model ------
mask_to_model <- function(pred_map, model, lst_r, cool_margin = 0.3, warm_margin = 0.5) {
  rng    <- range(model$model$lst)
  inside <- lst_r >= rng[1] - cool_margin & lst_r <= rng[2] + warm_margin
  mask(pred_map, inside, maskvalues = FALSE)
}

### Scattterplot -----
scatterplot_function <- function(data, sensor, predictor, response) {
  
  model_label <- data |>
    filter(response == .env$response) |>   # add sensor_name == .env$sensor if models are per sensor
    pull(label)
  
  logger_summary_composite_lst_f |>
    filter(sensor_name == .env$sensor) |>
    ggplot(aes(x = .data[[predictor]], y = .data[[response]],
               color = mat)) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey80") +
    geom_point(size = 4) +
    scale_color_viridis_c(name = "Logger MAT (°C)",
                          option = "H",
                          guide = guide_colorbar(
                            position = "inside",
                            title.position = "top",
                            direction = "horizontal",
                            order = 2,
                            barwidth = unit(5, "cm"),
                            barheight = unit(0.4, "cm"))) +
    annotation_custom(
      grid::textGrob(
        label = model_label,
        x = unit(0.03, "npc"), y = unit(0.97, "npc"),
        hjust = 0, vjust = 1,
        gp = grid::gpar(fontsize = 11.4, lineheight = 1.1)  # 11.4 pt ≈ size = 4
      )) +
    labs(x = "LST (°C)", y = resp_labels[[response]]) +
    theme_bw() +
    theme(
      panel.grid      = element_blank(),
      axis.text.x     = element_text(size = 16, color = "black"),
      axis.text.y     = element_text(size = 16, color = "black"),
      axis.title.y    = element_text(size = 18, hjust = 0.5, vjust = 0.5, color = "black"),
      axis.title.x    = element_text(size = 18, color = "black"),
      legend.text     = element_text(size = 14, color = "black", face = "plain"),
      legend.title    = element_text(size = 18, color = "black", face = "bold"),
      legend.position = "inside",
      legend.position.inside = c(0.75, 0.08),
      legend.background = element_blank())
}

### LST plots ----
lst_plots <- function(l) {
  ggplot() +
    geom_spatraster(data = composite_all[[l]]) +
    scale_fill_viridis_c(option = "A", name = NULL, alpha = 0.9,
                         breaks = scales::breaks_extended(n = 4), 
                         guide = guide_colorbar(
                           title.position = "top",
                           direction = "horizontal",
                           order = 1,
                           barwidth = unit(5, "cm"),
                           barheight = unit(0.4, "cm"))) +
    annotation_scale(location = "br",
                     pad_x = unit(0.2, "cm"), pad_y = unit(0.3, "cm"),
                     height = unit(0.45, "cm"),
                     text_cex = 1.3,
                     line_width = 1.5) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 3), 
                       labels = function(x) paste0(round(abs(x), 3), "°W")) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 4),
                       labels = function(y) paste0(round(abs(y), 2), "°S")) +
    coord_sf(expand = FALSE) +
    annotation_north_arrow(location = "br",
                           pad_x = unit(1.5, "cm"), pad_y = unit(0.8, "cm"),
                           height = unit(1.8, "cm"), width = unit(1.8, "cm"),
                           which_north = "true",
                           style = north_arrow_fancy_orienteering(text_size = 16)) +
    labs(x = NULL, y = NULL, title = l) +
    theme_bw() + 
    theme(
      panel.grid      = element_blank(),
      panel.border    = element_rect(fill = NA, color = "black", linewidth = 1),
      plot.title      = element_text(size = 22, color = "black", face = "bold"),
      axis.text.x     = element_text(size = 20, color = "black"),
      axis.text.y     = element_text(size = 20, color = "black"),
      axis.title.y    = element_text(size = 20, hjust = 0.5, vjust = 0.5, color = "black"),
      axis.title.x    = element_text(size = 20, color = "black"),
      legend.text     = element_text(size = 20, color = "black", face = "plain"),
      legend.title    = element_text(size = 20, color = "black", face = "bold"),
      legend.position = "inside",
      legend.position.inside = c(0.22, 0.9),
      legend.direction = "horizontal",
      legend.background = element_rect(fill = alpha("white", 0.3), colour = NA),
      legend.margin     = margin(4, 8, 4, 8),
      legend.key = element_blank(),
      legend.spacing.x = unit(1, "cm"))
}

# PROCESSING ###################################################################
## Turn TMS into a spatial file ----
tms_sf <- logger_summary_composite_f |> 
  filter(sensor_name %in% "TMS_T3") |> 
  distinct(locality_id, .keep_all = TRUE) |> 
  st_as_sf(coords = c("longitude", "latitude"),
           crs = 4326,
           remove = FALSE) |> 
  st_transform(crs(lst_utm))

## Extract LST values for each sensor ----
crs(lst_utm, describe = TRUE)
tms_sf_vec <- tms_sf |> 
  st_transform(crs(lst_utm)) |> 
  vect()

## Smooth LST (for extraction method comparison) -----
lst_buf30_r <- focal_mean(lst_utm, 30)
lst_buf60_r <- focal_mean(lst_utm, 60)
lst_hot_buf30_r <- focal_mean(lst_hot_utm, 30)
lst_hot_buf60_r <- focal_mean(lst_hot_utm, 60)

## Extract lst nearest, bilinear, buffer 30, and buffer 60 -----
lst_tms <- data.frame(
  logger_id    = tms_sf_vec$logger_id,
  lst_nearest  = terra::extract(lst_utm,     tms_sf_vec, method = "simple")[, 2],
  lst_bilinear = terra::extract(lst_utm,     tms_sf_vec, method = "bilinear")[, 2],
  lst_buf30    = terra::extract(lst_buf30_r, tms_sf_vec, method = "simple")[, 2],
  lst_buf60    = terra::extract(lst_buf60_r, tms_sf_vec, method = "simple")[, 2],
  lst_hot_nearest  = terra::extract(lst_hot_utm,     tms_sf_vec, method = "simple")[, 2],
  lst_hot_bilinear = terra::extract(lst_hot_utm,     tms_sf_vec, method = "bilinear")[, 2],
  lst_hot_buf30    = terra::extract(lst_hot_buf30_r, tms_sf_vec, method = "simple")[, 2],
  lst_hot_buf60    = terra::extract(lst_hot_buf60_r, tms_sf_vec, method = "simple")[, 2],
  lst_field_nearest = terra::extract(lst_field_utm, tms_sf_vec, method = "simple")[, 2]
)

## Tms_pts
tms_pts <- tms_sf |> 
  select(logger_id) |> 
  inner_join(logger_summary_composite_f |> 
               filter(sensor_name == "TMS_T3") |> 
               select(logger_id, mean_temp = mat),
             by = "logger_id")

## Final composite
logger_summary_composite_lst_f <- logger_summary_composite_f |> 
  left_join(lst_tms, by = "logger_id")

# ANALYSIS #####################################################################
cor.test(~ mat + dtr, data = logger_summary_composite_f |> filter(sensor_name == "TMS_T3"))

## Comparison between TMS_T2 and TMS_T3
resp <- c("mat", "tmax_avg", "peak_value")

cmp <- map(c("TMS_T2", "TMS_T3"), \(s)
           map(resp, \(r) fit_lst_models(logger_summary_composite_lst_f, r, s)) |>
             list_rbind() |> mutate(sensor = s)) |>
  list_rbind()

sd_tbl <- logger_summary_composite_lst_f |>
  filter(sensor_name %in% c("TMS_T2", "TMS_T3")) |>
  summarise(across(all_of(resp), \(x) sd(x, na.rm = TRUE)), .by = sensor_name) |>
  pivot_longer(-sensor_name, names_to = "response", values_to = "sd_resp")

cmp_f <- cmp |>
  filter(lst_type == "lst_nearest") |>
  left_join(sd_tbl, by = c("sensor" = "sensor_name", "response")) |>
  mutate(rmse_rel = loo_rmse / sd_resp) |>
  select(sensor, response, n_loggers, slope, adj.r.squared, pred_r2,
         loo_rmse, sd_resp, rmse_rel) |>
  arrange(response, sensor) |>
  print(n = Inf, width = Inf)


## MODEL MAT ~ LST ----------------
### Check distance among loggers 
distance_table <- tms_sf |> 
  distinct(locality_id, .keep_all = TRUE) |> 
  st_transform(crs(lst_utm))

distance_matrix <- distance_table |>
  st_distance() |> 
  units::drop_units()


diag(distance_matrix) <- NA
distance_table$nn_dist <- apply(distance_matrix, 1, min, na.rm = TRUE)   # distance to nearest logger (m)

distance_table |> st_drop_geometry() |> 
  select(logger_id, sensor_name, nn_dist) |> arrange(nn_dist) |> 
  print(n = 100)

# Loggers sharing an LST pixel
distance_table$pixel_id <- cellFromXY(lst_utm, st_coordinates(distance_table))
count(st_drop_geometry(distance_table), pixel_id) |> filter(n > 1)
count(st_drop_geometry(distance_table), pixel_id)

### Models -----
#### General models
lst_models <- map(c("mat", "tmax_avg", "tmin_avg", "peak_value"),
                  \(r) fit_lst_models(logger_summary_composite_lst_f, r, "TMS_T3")) |> 
  list_rbind()

lst_models |> 
  filter_out(str_detect(lst_type, "hot")) |>
  select(response, lst_type, intercept, slope, adj.r.squared, pred_r2, pvalue, loo_rmse) |> 
  arrange(response, loo_rmse) ## The best model is the lst_nearest

#### Season models
season_models <- map(c("tmean_dry", "tmean_wet", "tmax_dry"),
                     \(r) fit_lst_models(logger_summary_composite_lst_f, r, "TMS_T3")) |> 
  list_rbind()

season_models |> 
  filter_out(str_detect(lst_type, "hot")) |>
  select(response, lst_type, intercept, slope, adj.r.squared, pred_r2, pvalue, loo_rmse) |> 
  arrange(response, loo_rmse)

#### Hot models
hot_models <- map(c("tmax_dry", "peak_value", "tmax_avg", "tmax_p95"),
                  \(r) fit_lst_models(logger_summary_composite_lst_f, r, "TMS_T3")) |> 
  list_rbind()

hot_models |> 
  filter(lst_type %in% c("lst_nearest", "lst_hot_nearest")) |>
  select(response, lst_type, intercept, slope, adj.r.squared, pred_r2, pvalue, loo_rmse) |> 
  arrange(response, desc(pred_r2))

#### Field models
field_2025_models <- map(c("tmean_field_2025", "tmax_field_2025", "tmin_field_2025"),
                         \(r) fit_lst_models(logger_summary_composite_lst_f, r, "TMS_T3")) |> 
  list_rbind()

field_2025_models |> 
  filter(lst_type %in% c("lst_nearest", "lst_field_nearest")) |> 
  select(response, lst_type, intercept, slope, adj.r.squared, pred_r2, loo_rmse) |> 
  arrange(lst_type, desc(pred_r2))


## MAT and Tmax for the entire area ----
### Predict MAT and Tmax ----
lst_r <- lst_utm
names(lst_r) <- "lst"

m_mat  <- lst_models |> filter(response == "mat", lst_type == "lst_nearest") |> pull(model) |> pluck(1)
m_tmax_daily <- lst_models |> filter(response == "tmax_avg", lst_type == "lst_nearest") |> pull(model) |> pluck(1)
m_tmax_peak <- lst_models |> filter(response == "peak_value", lst_type == "lst_nearest") |> pull(model) |> pluck(1)

m_tmax_dry <- season_models |> filter(response == "tmax_dry", lst_type == "lst_nearest") |> pull(model) |> pluck(1)
m_tmean_dry <- season_models |> filter(response == "tmean_dry", lst_type == "lst_nearest") |> pull(model) |> pluck(1)
m_tmean_wet <- season_models |> filter(response == "tmean_wet", lst_type == "lst_nearest") |> pull(model) |> pluck(1)


mat_map        <- predict(lst_r, m_mat)
tmax_daily_map <- predict(lst_r, m_tmax_daily)
tmax_peak_map  <- predict(lst_r, m_tmax_peak)

tmax_dry_map          <- predict(lst_r, m_tmax_dry)
tmean_dry_map         <- predict(lst_r, m_tmean_dry)
tmean_wet_map         <- predict(lst_r, m_tmean_wet)

names(mat_map)        <- "mat"
names(tmax_daily_map) <- "tmax_daily"
names(tmax_peak_map)  <- "tmax_peak"

names(tmax_dry_map)         <- "tmax_dry"
names(tmean_dry_map)        <- "tmean_dry"
names(tmean_wet_map)        <- "tmean_wet"

### Mask extrapolation
lst_range <- range(m_mat$model$lst); lst_range
lst_vals <- values(lst_r, na.rm = TRUE)

sum(lst_vals < lst_range[1])                       # n cool pixels
min(lst_vals) - lst_range[1]                        # how far below 
sum(lst_vals > lst_range[2])                        # n hot pixels
max(lst_vals) - lst_range[2]                        # how far above

# How far above the warmest logger are the river-strip pixels?
hot_px <- lst_r > lst_range[2]
plot(hot_px)                                    # where they are
sort(values(lst_r)[values(hot_px) == TRUE])     # how much hotter

# Coolest pixels are at most 0.24 °C (LST) below the coolest logger (~0.1 °C of MAT),
# so mild extrapolation is acceptable (0.3 °C margin). Hottest pixels exceed the
# warmest logger by up to 5.2 °C (LST) and are masked.

list(mat = m_mat, tmax_daily = m_tmax_daily, tmax_peak = m_tmax_peak,
     tmax_dry = m_tmax_dry, tmean_dry = m_tmean_dry, tmean_wet = m_tmean_wet) |>
  map(\(m) range(m$model$lst))

mat_map_masked              <- mask_to_model(mat_map,              m_mat,        lst_r = lst_r)
tmax_daily_map_masked       <- mask_to_model(tmax_daily_map,       m_tmax_daily, lst_r = lst_r)
tmax_peak_map_masked        <- mask_to_model(tmax_peak_map,        m_tmax_peak,  lst_r = lst_r)
tmax_dry_map_masked         <- mask_to_model(tmax_dry_map,         m_tmax_dry,   lst_r = lst_r)
tmean_dry_map_masked        <- mask_to_model(tmean_dry_map,        m_tmean_dry,  lst_r = lst_r)
tmean_wet_map_masked        <- mask_to_model(tmean_wet_map,        m_tmean_wet,        lst_r = lst_r)

### Checke masked pixels ----
n_valid  <- global(!is.na(lst_r), "sum")[[1]]                         
n_masked <- global(is.na(mat_map_masked) & !is.na(mat_map), "sum")[[1]]
n_mapped <- global(!is.na(mat_map_masked), "sum")[[1]]

c(valid = n_valid, mapped = n_mapped, masked = n_masked,
  pct_masked = 100 * n_masked / n_valid,
  na_in_lst  = ncell(lst_r) - n_valid) 

rng <- range(m_mat$model$lst)
c(hot  = global(lst_r > rng[2] + 0.5, "sum", na.rm = TRUE)[[1]],
  cool = global(lst_r < rng[1] - 0.3, "sum", na.rm = TRUE)[[1]])

ndvi <- composite_all$NDVI
masked_px <- is.na(mat_map_masked) & !is.na(mat_map)

global(mask(ndvi, masked_px, maskvalues = FALSE), "mean", na.rm = TRUE)    # NDVI of masked pixels
global(mask(ndvi, !masked_px, maskvalues = FALSE), "mean", na.rm = TRUE)   # NDVI of mapped pixels

### Sensitivity: MAT model without the 2025 cohort ----
cohort_2025 <- c("TMS_24", "TMS_25", "TMS_26", "TMS_27")

d <- logger_summary_composite_lst_f |>
  filter(sensor_name == "TMS_T3") |>
  mutate(lst = lst_nearest)

calib_excl <- d |> 
  filter(!logger_id %in% cohort_2025)

m_mat_excl <- lm(mat ~ lst, data = calib_excl)
summary(m_mat_excl)

mat_map_excl <- predict(lst_r, m_mat_excl)
names(mat_map_excl) <- "mat_excl2025"
mat_map_excl_masked <- mask_to_model(mat_map_excl, m_mat_excl, lst_r = lst_r)

diff_map <- mat_map_masked - mat_map_excl_masked
global(abs(diff_map), "max",  na.rm = TRUE)
global(abs(diff_map), "mean", na.rm = TRUE)
 hot <- lst_r >= quantile(values(lst_r), 0.95, na.rm = TRUE)
global(mask(abs(diff_map), hot, maskvalues = FALSE), "mean", na.rm = TRUE)

# Sensitivity summary: all 23 vs. without the 2025 cohort
bind_rows(
  all_23   = c(loo_cv(d, "mat"),          adj_r2 = summary(m_mat)$adj.r.squared),
  excl_19  = c(loo_cv(calib_excl, "mat"), adj_r2 = summary(m_mat_excl)$adj.r.squared),
  .id = "model"
)
coef(m_mat_excl)

# Overprediction
logger_summary_composite_lst_f |>
  filter(sensor_name == "TMS_T3", logger_id %in% cohort_2025) |>
  mutate(overpred = predict(m_mat, newdata = pick(everything()) |> mutate(lst = lst_nearest)) - mat) |>
  summarise(min = min(overpred), max = max(overpred), mean = mean(overpred))

### Sensitivity: MAT model without hottest TMS ----
hottest <- logger_summary_composite_lst_f |> 
  filter(sensor_name %in% "TMS_T3") |> slice_max(mat, n = 3) |> pull(logger_id)

hot_excl <- logger_summary_composite_lst_f |>
  filter(sensor_name == "TMS_T3") |>
  mutate(lst = lst_nearest) |> 
  filter(!logger_id %in% hottest)

m_mat_hot_excl <- lm(mat ~ lst, data = hot_excl)
summary(m_mat_hot_excl)

mat_map_hot_excl <- predict(lst_r, m_mat_hot_excl)
names(mat_map_hot_excl) <- "hot_tms"
mat_map_hot_excl_masked <- mask_to_model(mat_map_hot_excl, m_mat_hot_excl, lst_r = lst_r)

diff_map_hot <- mat_map_masked - mat_map_hot_excl_masked
global(abs(diff_map_hot), "max",  na.rm = TRUE)
global(abs(diff_map_hot), "mean", na.rm = TRUE)
hot_common <- lst_r >= quantile(values(lst_r), 0.90, na.rm = TRUE)
global(mask(abs(diff_map_hot), hot_common, maskvalues = FALSE), "mean", na.rm = TRUE)

# Sensitivity summary: all 23 vs. without the hottest
bind_rows(
  all_23   = c(loo_cv(d, "mat"),          adj_r2 = summary(m_mat)$adj.r.squared),
  excl_hot  = c(loo_cv(hot_excl, "mat"), adj_r2 = summary(m_mat_hot_excl)$adj.r.squared),
  .id = "model"
)
coef(m_mat_hot_excl)

sens_tbl <- tibble(
  model = c("All loggers", "Excl. 2025 cohort (TMS_24-27)", "Excl. hottest three (TMS_01, 02, 22)"),
  n     = c(nobs(m_mat), nobs(m_mat_excl), nobs(m_mat_hot_excl)),
  intercept = c(coef(m_mat)[[1]], coef(m_mat_excl)[[1]], coef(m_mat_hot_excl)[[1]]),
  slope     = c(coef(m_mat)[[2]], coef(m_mat_excl)[[2]], coef(m_mat_hot_excl)[[2]]),
  adj_r2    = c(summary(m_mat)$adj.r.squared, summary(m_mat_excl)$adj.r.squared,
                summary(m_mat_hot_excl)$adj.r.squared),
  sd_resp   = c(sd(model.frame(m_mat)$mat), sd(model.frame(m_mat_excl)$mat), 
                sd(model.frame(m_mat_hot_excl)$mat))) |>
  bind_cols(bind_rows(loo_cv(d, "mat"), loo_cv(calib_excl, "mat"), loo_cv(hot_excl, "mat"))) |>
  mutate(rmse_rel = loo_rmse / sd_resp) |> 
  mutate(across(where(is.numeric) & !n, \(x) round(x, 2))) |> 
  select(model,n, intercept, slope, adj_r2, pred_r2, loo_rmse, sd_resp, rmse_rel)

### Extract per-logger fit values for the MAT model -----
mat_fit_logger <- logger_summary_composite_lst_f |> 
  filter(sensor_name == "TMS_T3") |> 
  select(logger_id, sensor_name, mat, lst = lst_nearest) |>
  mutate(mat_fitted = predict(m_mat, newdata = pick(lst)),
         mat_resid  = mat - mat_fitted,
         mat_loo_pred = map_dbl(row_number(), \(i) {
           fit <- lm(mat ~ lst, data = pick(mat, lst)[-i, ])
           predict(fit, newdata = pick(lst)[i, ])
         }),
         mat_loo_resid = mat - mat_loo_pred) |> 
  select(logger_id, sensor_name, starts_with("mat_"))

logger_summary_composite_lst_f_2 <- logger_summary_composite_lst_f |> 
  left_join(mat_fit_logger, by = join_by(logger_id, sensor_name))


## Moran´s I for autocorrelation -----------------
### Residuals ----
mat_lst_model <- lst_models[lst_models$lst_type == "lst_nearest" & lst_models$response == "mat", ]$model[[1]]
mat_lst_residuals <- mat_lst_model$residuals

tms_pts |> 
  st_drop_geometry() |> 
  mutate(residuals = mat_lst_residuals) |> 
  print(n = 23)

### Weights matrix ----
weights_matrix <- 1 / (distance_matrix)
diag(weights_matrix) <- 0

listw_wm <- mat2listw(weights_matrix, style = "W")
lm.morantest(mat_lst_model, listw_wm, zero.policy = NULL)
set.seed(4321)
moran.mc(mat_lst_residuals, listw_wm, nsim = 9999)

### Weights matrix square ----
weights_matrix_square <- 1 / (distance_matrix^2)
diag(weights_matrix_square) <- 0

listw_wms <- mat2listw(weights_matrix_square, style = "W")
lm.morantest(mat_lst_model, listw_wms, zero.policy = NULL)
set.seed(4321)
moran.mc(mat_lst_residuals, listw_wms, nsim = 9999)

### 5 nearest neighbors
coords_5 <- st_coordinates(st_centroid(tms_sf))
knn_5 <- knearneigh(coords_5, k = 5)
nb_5 <- knn2nb(knn_5)
listw_5 <- nb2listw(nb_5, style = "W")

lm.morantest(mat_lst_model, listw_5, zero.policy = NULL)
set.seed(4321)
moran.mc(mat_lst_residuals, listw_5, nsim = 9999)

### 5 nearest neighbors excluding 2025 cohort
coords_5_excl <- st_coordinates(st_centroid(tms_sf |> 
                                         filter(!logger_id %in% cohort_2025)))
knn_5_excl <- knearneigh(coords_5_excl, k = 5)
nb_5_excl <- knn2nb(knn_5_excl)
listw_5_excl <- nb2listw(nb_5_excl, style = "W")

lm.morantest(m_mat_excl, listw_5_excl, zero.policy = NULL)
set.seed(4321)
moran.mc(m_mat_excl$residuals, listw_5_excl, nsim = 9999)




# VISUALIZE ####################################################################
## Correlation between MAT and LST ------
lst_model_labels <- lst_models |>
  filter(lst_type == "lst_nearest") |> 
  mutate(label = sprintf(
    "y = %.2f + %.2f × LST\nadj. R² = %.2f, pred. R² = %.2f\nLOO-RMSE = %.2f °C, p = %s",
    intercept, slope, adj.r.squared, pred_r2, loo_rmse, format.pval(pvalue, digits = 2)))

lst_season_models_labels <- season_models |> 
  filter(lst_type == "lst_nearest") |> 
  mutate(label = sprintf(
    "y = %.2f + %.2f × LST\nadj. R² = %.2f, pred. R² = %.2f\nLOO-RMSE = %.2f °C, p = %s",
    intercept, slope, adj.r.squared, pred_r2, loo_rmse, format.pval(pvalue, digits = 2)))


resp_labels <- c(mat        = "MAT (°C)", 
                 tmax_avg   = "Mean daily Tmax (°C)",
                 tmin_avg   = "Mean daily Tmin (°C)", 
                 peak_value = "Warmest-month Tmax (°C)",
                 tmean_dry  = "Dry season mean T (°C)",
                 tmax_dry   = "Dry season max T (°C)",
                 tmean_wet  = "Wet season mean T (°C)",
                 tmean_day   = "Daytime mean T (°C)",
                 tmean_night = "Nighttime mean T (°C)")

# call with strings
sp_mat_lst  <- scatterplot_function(lst_model_labels, "TMS_T3", "lst_nearest", "mat"); sp_mat_lst
sp_thot_lst <- scatterplot_function(lst_model_labels,"TMS_T3", "lst_nearest", "peak_value"); sp_thot_lst
sp_tmin_lst <- scatterplot_function(lst_model_labels,"TMS_T3", "lst_nearest", "tmin_avg"); sp_tmin_lst
sp_tmax_lst <- scatterplot_function(lst_model_labels,"TMS_T3", "lst_nearest", "tmax_avg"); sp_tmax_lst

all_model_tms_lst <- wrap_plots(sp_mat_lst, sp_thot_lst, sp_tmin_lst, sp_tmax_lst, 
           tag_level = "new",
           axes = "collect_x", axis_titles = "collect_x", guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & 
  theme(legend.position = "bottom",
          plot.tag = element_text(face = "bold", size = 16))


all_model_tms_lst_f <- wrap_plots(sp_mat_lst, sp_thot_lst,
                                tag_level = "new",
                                axes = "collect_x", axis_titles = "collect_x", guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & 
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 16))

# Season
sp_tmaxdry_lst <-scatterplot_function(lst_season_models_labels, "TMS_T3", "lst_nearest", "tmax_dry"); sp_tmaxdry_lst
sp_tmeandry_lst <-scatterplot_function(lst_season_models_labels, "TMS_T3", "lst_nearest", "tmean_dry"); sp_tmeandry_lst
sp_tmeanwet_lst <-scatterplot_function(lst_season_models_labels, "TMS_T3", "lst_nearest", "tmean_wet"); sp_tmeanwet_lst

seasons_model_tms_lst <- wrap_plots(sp_tmeanwet_lst, sp_tmeandry_lst, sp_tmaxdry_lst, 
                                tag_level = "new",
                                axes = "collect_x", axis_titles = "collect_x", guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & 
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 16))

## MAT map with sensors in the map -----
mat_lims <- range(c(values(mat_map_masked, na.rm = TRUE), tms_pts$mean_temp))

map_mat_loggers <- ggplot() +
  geom_spatraster(data = mat_map_masked) +
  scale_fill_viridis_c(name = "MAT (°C)",
                       option = "H", alpha = 0.9,
                       limits = mat_lims,
                       na.value = "transparent",
                       guide = guide_colorbar(
                         position = "inside",
                         title.position = "top",
                         direction = "horizontal",
                         order = 1,
                         barwidth = unit(5, "cm"),
                         barheight = unit(0.4, "cm"))) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3), 
                     labels = function(x) paste0(round(abs(x), 3), "°W")) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 4),
                     labels = function(y) paste0(round(abs(y), 2), "°S")) +
  geom_sf(data = tms_pts, aes(fill = mean_temp), shape = 21, colour = "black", 
          size = 6) +
  geom_text_repel(data = tms_pts,
                  aes(label = str_remove(logger_id, "TMS_"), geometry = geometry),
                  stat = "sf_coordinates",
                  size = 5, fontface = "bold",
                  min.segment.length = 0,     
                  box.padding = 0.5,
                  max.overlaps = Inf,
                  bg.colour = "white", bg.r = 0.15) +
  coord_sf(expand = FALSE) +
  annotation_scale(location = "br",
                   pad_x = unit(0.2, "cm"), pad_y = unit(0.3, "cm"),
                   height = unit(0.45, "cm"),
                   text_cex = 1.3,
                   line_width = 1.5) +
  annotation_north_arrow(location = "br",
                         pad_x = unit(1.5, "cm"), pad_y = unit(0.8, "cm"),
                         height = unit(1.8, "cm"), width = unit(1.8, "cm"),
                         which_north = "true",
                         style = north_arrow_fancy_orienteering(text_size = 16)) +
  labs(x = NULL, y = NULL) +
  theme_bw() + 
  theme(
    panel.grid      = element_blank(),
    panel.border    = element_rect(fill = NA, color = "black", linewidth = 1),
    axis.text.x     = element_text(size = 16, color = "black"),
    axis.text.y     = element_text(size = 16, color = "black"),
    axis.title.y    = element_text(size = 20, hjust = 0.5, vjust = 0.5, color = "black"),
    axis.title.x    = element_text(size = 20, color = "black"),
    legend.text     = element_text(size = 14, color = "black", face = "plain"),
    legend.title    = element_text(size = 18, color = "black", face = "bold"),
    legend.position = "inside",
    legend.position.inside = c(0.15, 0.9),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.3), colour = NA),
    legend.margin     = margin(4, 8, 4, 8),
    legend.key = element_blank(),
    legend.spacing.x = unit(1, "cm"))

map_mat_loggers

## LST Map ----
lyr_names <- names(composite_all)
# Combine them using patchwork (which allows independent axes)
lst_plots_f <- wrap_plots(lapply(lyr_names, lst_plots), ncol = 2) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 18))
lst_plots_f

## Tables -----
## Summary table loggers TMS_T1
table_loggers_tms_t1 <- logger_summary_composite_lst_f |> 
  filter(sensor_name == "TMS_T1") |>
  left_join(install_detect |> select(logger_id, install_date), by = "logger_id") |> 
  left_join(daily |> 
              filter(sensor_name == "TMS_T1") |> 
              summarise(end_date = max(date), n_days = n(), .by = logger_id),
            by = "logger_id") |> 
  select(logger_id, install_date, end_date, n_days, min_years,
         mat, tmax_avg, tmin_avg, dtr, peak_value, tmax_p95, lst_nearest) |> 
  arrange(mat) |> 
  mutate(across(where(is.numeric) & !c(n_days, min_years), \(x) round(x, 2)))

ft_tms_t1 <- table_loggers_tms_t1 |> 
  mutate(logger_id = str_remove(logger_id, "TMS_")) |> 
  flextable() |> 
  set_header_labels(
    logger_id    = "Logger",
    install_date = "Installed",
    end_date     = "Last date",
    n_days       = "Days",
    min_years    = "Min. years",
    mat          = "MAT (°C)",
    tmax_avg     = "Tmax (°C)",
    tmin_avg     = "Tmin (°C)",
    dtr          = "DTR (°C)",
    peak_value   = "Warmest-month Tmax (°C)",
    tmax_p95     = "Tmax P95 (°C)",
    lst_nearest  = "LST (°C)") |> 
  colformat_double(digits = 2) |> 
  colformat_int(big.mark = "") |> 
  theme_booktabs() |>                       
  fontsize(size = 9, part = "all") |> 
  font(fontname = "Arial", part = "all") |> 
  bold(part = "header") |> 
  align(align = "center", part = "all") |> 
  align(j = "logger_id", align = "left", part = "all") |> 
  autofit(); ft_tms_t1 

## Summary table loggers TMS_T3
table_loggers_tms_t3 <- logger_summary_composite_lst_f |> 
  filter(sensor_name == "TMS_T3") |>
  left_join(install_detect |> select(logger_id, install_date), by = "logger_id") |> 
  left_join(daily |> 
              filter(sensor_name == "TMS_T3") |> 
              summarise(end_date = max(date), n_days = n(), .by = logger_id),
            by = "logger_id") |> 
  select(logger_id, install_date, end_date, n_days, min_years,
         mat, tmax_avg, tmin_avg, dtr, peak_value, tmax_p95, lst_nearest, river_distance) |> 
  arrange(desc(mat)) |> 
  mutate(across(where(is.numeric) & !c(n_days, min_years), \(x) round(x, 2)))

ft_tms_t3 <- table_loggers_tms_t3 |> 
  mutate(logger_id = str_remove(logger_id, "TMS_")) |> 
  flextable() |> 
  set_header_labels(
    logger_id    = "Logger",
    install_date = "Installed",
    end_date     = "Last date",
    n_days       = "Days",
    min_years    = "Min. years",
    mat          = "MAT (°C)",
    tmax_avg     = "Tmax (°C)",
    tmin_avg     = "Tmin (°C)",
    dtr          = "DTR (°C)",
    peak_value   = "Warmest-month Tmax (°C)",
    tmax_p95     = "Tmax P95 (°C)",
    lst_nearest  = "LST (°C)",
    river_distance = "Distance to the BR (m)") |> 
  colformat_double(digits = 2) |> 
  colformat_int(big.mark = "") |> 
  theme_booktabs() |>                       
  fontsize(size = 9, part = "all") |> 
  font(fontname = "Arial", part = "all") |> 
  bold(part = "header") |> 
  align(align = "center", part = "all") |> 
  align(j = "logger_id", align = "left", part = "all") |> 
  autofit(); ft_tms_t3   


## Summary table VWC
table_loggers_vwc <- moy |> 
  filter(sensor_name == "VWC_moisture") |> 
  mutate(season = assign_season(month)) |> 
  summarise(
    vwc_annual     = mean(moy_tmean),
    vwc_wet        = mean(moy_tmean[season == "wet"]),
    vwc_dry        = mean(moy_tmean[season == "dry"]),
    vwc_min        = min(moy_tmean),
    driest_month   = month.abb[month[which.min(moy_tmean)]],
    .by = logger_id) |> 
  left_join(logger_summary_composite_lst_f |> 
              filter(sensor_name == "TMS_T3") |> 
              select(logger_id, mat),
            by = "logger_id") |> 
  arrange(mat) |> 
  select(-mat)

ft_vwc <- table_loggers_vwc |> 
  mutate(logger_id = str_remove(logger_id, "TMS_")) |> 
  flextable() |> 
  set_header_labels(
    logger_id      = "Logger",
    vwc_annual     = "Annual",
    vwc_wet        = "Wet",
    vwc_dry        = "Dry",
    vwc_min        = "Minimum",
    driest_month   = "Driest month") |> 
  colformat_double(digits = 2) |> 
  theme_booktabs() |> 
  fontsize(size = 9, part = "all") |> 
  font(fontname = "Arial", part = "all") |> 
  bold(part = "header") |> 
  align(align = "center", part = "all") |> 
  align(j = "logger_id", align = "left", part = "all") |> 
  autofit(); ft_vwc


# EXPORT #######################################################################
## Data -----
write_rds(logger_summary_composite_lst_f_2, "data/processed/tms/logger_summary_composite_lst_f.rds")
write_csv(lst_tms, "data/processed/tms/lst_at_loggers.csv")

bind_rows(lst_models, season_models, hot_models, field_2025_models, daynight_models) |>
  select(response, lst_type, intercept, slope, adj.r.squared, pred_r2, pvalue, loo_rmse, n_loggers) |>
  write_csv("results/tables/lst_models_summary.csv")

## Rasters -----
writeRaster(mat_map_masked, "data/processed/mat_map_2021-2026.tif", overwrite = TRUE)
writeRaster(tmax_daily_map_masked, "data/processed/tmax_daily_map_2021-2026.tif", overwrite = TRUE)
writeRaster(tmax_peak_map_masked, "data/processed/tmax_peak_map_2021-2026.tif", overwrite = TRUE)
writeRaster(tmax_dry_map_masked, "data/processed/tmax_dry_map_2021-2026.tif", overwrite = TRUE)
writeRaster(tmean_dry_map_masked, "data/processed/tmean_dry_map_2021-2026.tif", overwrite = TRUE)
writeRaster(tmean_wet_map_masked, "data/processed/tmean_wet_map_2021-2026.tif", overwrite = TRUE)
writeRaster(mat_map_excl_masked, "data/processed/mat_map_excl2025_2021-2026.tif", overwrite = TRUE)
writeRaster(tmean_day_map_masked, "data/processed/tmean_day_map_2021-2026.tif", overwrite = TRUE)

## Shapefiles ----
write_sf(tms_sf, "data/processed/tms_sf.gpkg")


## Figures -----
### Scatterplots ----
ggsave("results/img/png/all_model_tms_lst_full.png", all_model_tms_lst,
       width = 10, height = 6, dpi = 300, bg = "white")
ggsave("results/img/pdf/all_model_tms_lst_full.pdf", all_model_tms_lst,
       width = 10, height = 6, dpi = 300, bg = "white")



ggsave("results/img/png/all_model_tms_lst.png", all_model_tms_lst_f,
       width = 10, height = 6, dpi = 300, bg = "white")
ggsave("results/img/pdf/all_model_tms_lst.pdf", all_model_tms_lst_f,
       width = 10, height = 6, dpi = 300, bg = "white")

ggsave("results/img/png/seasons_model_tms_lst.png", seasons_model_tms_lst,
       width = 14, height = 6, dpi = 300, bg = "white")
ggsave("results/img/pdf/seasons_model_tms_lst.pdf", seasons_model_tms_lst,
       width = 14, height = 6, dpi = 300, bg = "white")


### Map -----
e <- ext(mat_map_masked)
map_ratio <- (e$ymax - e$ymin) / (e$xmax - e$xmin)   # height / width

ggsave("results/img/png/map_mat_loggers.png", map_mat_loggers,
       width = 9, height = 9 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")

ggsave("results/img/pdf/map_mat_loggers.pdf", map_mat_loggers,
       width = 9, height = 9 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")


ggsave("results/img/png/lst_plots_f.png", lst_plots_f,
       width = 22, height = 22 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")

ggsave("results/img/pdf/lst_plots_f.pdf", lst_plots_f,
       width = 9, height = 9 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")


## Tables ----
save_as_docx(ft_tms_t3, path = "results/tables/table_loggers_tms_t3.docx")
save_as_docx(ft_tms_t1, path = "results/tables/table_loggers_tms_t1.docx")
save_as_docx(ft_vwc, path = "results/tables/table_loggers_tms_vwc.docx")
sens_tbl |> flextable() |> autofit() |> save_as_docx(path = "results/tables/mat_sensitivity_models.docx")
write_csv(cmp_f, "results/tables/t2_vs_t3_composite_models.csv")
write_csv(sens_tbl, "results/tables/mat_sensitivity_models.csv")

