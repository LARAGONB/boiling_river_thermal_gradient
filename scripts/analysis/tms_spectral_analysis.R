################################################################################
# LST tracks below-canopy air temperatures
################################################################################
#
# Lina Marcela Aragón Baquero
# linamaragonb@gmail.com
# Date:
#
# Description: This code matches scenes with TMS-4 T3 data to check if satellite
# derived data tracks microclimate data
#
################################################################################
#
# SET UP #######################################################################
## Load packages ----------------------------------------------------------------
pkgs <- c("data.table", "tidyverse", "terra", "lme4", "lmerTest", "performance",
          "see", "ggeffects", "patchwork")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data --------------------------------------------------------------------
### Clear landsat scences from the LST processing script
all_good_scenes <- read_csv("data/processed/landsat_scenes/all_good_scene_metadata.csv")
all_good_scenes_tif <- paste0("data/processed/landsat_scenes/", all_good_scenes$scene_id, ".tif")

final_scenes <- lapply(all_good_scenes_tif, rast)
names(final_scenes) <- sub("\\.tif$", "", basename(all_good_scenes_tif))

### TMS-4 data alredy cleaned by applying instalation buffer and exclusions
tms_clean_f <- read_rds("data/processed/tms/tms_clean_f.rds")
logger_summary_composite_f <- read_rds("data/processed/tms/logger_summary_composite_f.rds")

## Load functions ---------------------------------------------------------------
### LOO cross-validation: RMSE and predictive R2 ----
loo_cv_group <- function(df, response) {
  df <- df[!is.na(df[[response]]) & !is.na(df$lst), ]
  f_mixed <- reformulate(c("lst", "(1 | logger_id)", "(1 | scene_id)"), response = response)
  err <- unlist(lapply(unique(df$logger_id), \(g) {
    test <- df$logger_id == g
    fit  <- suppressMessages(lmerTest::lmer(f_mixed, data = df[!test, ]))
    predict(fit, newdata = df[test, ], re.form = NA) - df[[response]][test]
  }))
  y <- df[[response]]
  c(loo_rmse = sqrt(mean(err^2)),
    pred_r2  = 1 - sum(err^2) / sum((y - mean(y))^2))
}

### Fit LST models for any response ----
fit_lst_models <- function(data, response, sensor) {
  f_mixed <- reformulate(c("lst", "(1 | logger_id)", "(1 | scene_id)"), response = response)
  
  data |> 
    filter(sensor_name == sensor) |> 
    pivot_longer(cols = starts_with("lst"), names_to = "lst_type", values_to = "lst") |> 
    filter(!is.na(.data[[response]]), !is.na(lst)) |>  
    nest(.by = lst_type) |> 
    mutate(
      model      = map(data, \(df) lmerTest::lmer(f_mixed, data = df)),
      anova      = map(model, anova),
      fstatistic = map_dbl(anova, \(a) a$`F value`[[1]]),
      df         = map_chr(anova, \(a) sprintf("%d - %.1f", a$NumDF[[1]], a$DenDF[[1]])),
      pvalue     = map_dbl(anova, \(a) a$`Pr(>F)`[[1]]),
      r2         = map(model, performance::r2),
      r2_marginal    = map_dbl(r2, "R2_marginal"),
      r2_conditional = map_dbl(r2, "R2_conditional"),
      icc        = map(model, \(m) performance::icc(m, by_group = TRUE)),
      icc_scene  = map_dbl(icc, \(i) i$ICC[i$Group == "scene_id"]),
      icc_logger = map_dbl(icc, \(i) i$ICC[i$Group == "logger_id"]),
      intercept  = map_dbl(model, \(m) fixef(m)[["(Intercept)"]]),
      slope      = map_dbl(model, \(m) fixef(m)[["lst"]]),
      loo        = map(data, \(df) loo_cv_group(df, .env$response)),
      loo_rmse   = map_dbl(loo, "loo_rmse"),
      pred_r2    = map_dbl(loo, "pred_r2"),
      response   = .env$response,
      n_obs      = map_int(model, nobs),
      n_loggers  = map_int(model, \(m) ngrps(m)[["logger_id"]]),
      n_scenes = map_int(model, \(m) lme4::ngrps(m)[["scene_id"]]))
}

### Leave-one-logger-out predictions -----
cv_predictions <- function(model_row) {
  d <- model_row$data[[1]]
  f <- formula(model_row$model[[1]])
  d$pred_cv <- NA_real_
  for (g in unique(d$logger_id)) {
    test <- d$logger_id == g
    fit  <- suppressMessages(lmerTest::lmer(f, data = d[!test, ]))
    d$pred_cv[test] <- predict(fit, newdata = d[test, ], re.form = NA)
  }
  d
}

### Scenes check ----
sens_check <- function(model_row, min_loggers = 5) {
  m <- model_row$model[[1]]
  d <- model_row$data[[1]]
  keep <- d |> count(scene_id) |> filter(n >= min_loggers) |> pull(scene_id)
  m_sens <- lmerTest::lmer(formula(m), data = filter(d, scene_id %in% keep))
  r2_sens <- performance::r2(m_sens)
  tibble(slope_full     = fixef(m)[["lst"]],
         slope_sens     = fixef(m_sens)[["lst"]],
         r2m_sens       = r2_sens$R2_marginal,
         r2c_sens       = r2_sens$R2_conditional,
         p_sens         = anova(m_sens)$`Pr(>F)`[[1]],
         n_obs_sens     = nobs(m_sens),
         scenes_dropped = n_distinct(d$scene_id) - length(keep))
}

### Model diagnostics ----
### Model diagnostics -----
model_qc <- function(model_row) {
  m <- model_row$model[[1]]
  d_resid <- model_row$data[[1]] |> mutate(resid = residuals(m))
  
  print(check_model(m))
  
  # Largest residuals
  d_resid |> 
    slice_max(resid, n = 10) |> 
    select(logger_id, scene_id, lst, value, resid) |> 
    print()
  
  # Mean residual per logger and year (a logger whose residual swings
  # > ~3 °C between years needs checking in the TMS processing script)
  d_resid |> 
    mutate(year = substr(scene_id, 18, 21)) |> 
    summarise(mean_resid = mean(resid), .by = c(logger_id, year)) |> 
    pivot_wider(names_from = year, values_from = mean_resid) |> 
    print(n = 30)
}

### Model labels ----
add_label <- function(models) {
  models |> 
    mutate(label = sprintf(
      "y = %.2f + %.2f × LST\nR²m = %.2f, R²c = %.2f, pred. R² = %.2f\nLOO-RMSE = %.2f °C, p = %s",
      intercept, slope, r2_marginal, r2_conditional, pred_r2, loo_rmse,
      format.pval(pvalue, digits = 2)))
}

### Scatterplot with fixed-effect line and 95% CI -----
scatterplot_scene <- function(model_row, logger_info, y_lab, col_lims = NULL) {
  d <- model_row$data[[1]] |> 
    left_join(logger_info, by = c("logger_id", "sensor_name"))
  
  pred <- predict_response(model_row$model[[1]], terms = "lst [all]", type = "fixed") |> 
    as_tibble()
  
  ggplot(d, aes(x = lst, y = value)) +
    geom_ribbon(data = pred, aes(x = x, ymin = conf.low, ymax = conf.high),
                inherit.aes = FALSE, fill = "grey80") +
    geom_point(aes(color = mat), size = 2.5, alpha = 1) +
    geom_line(data = pred, aes(x = x, y = predicted),
              inherit.aes = FALSE, colour = "black", linewidth = 1) +
    scale_color_viridis_c(name = "Logger MAT (°C)", option = "H", limits = col_lims,
                          guide = guide_colorbar(title.position = "top",
                                                 direction = "horizontal",
                                                 barwidth = unit(5, "cm"),
                                                 barheight = unit(0.4, "cm"))) +
    annotation_custom(grid::textGrob(
      label = model_row$label,
      x = unit(0.03, "npc"), y = unit(0.97, "npc"), hjust = 0, vjust = 1,
      gp = grid::gpar(fontsize = 13, lineheight = 1.1))) +
    labs(x = "LST (°C)", y = y_lab) +
    theme_bw() +
    theme(panel.grid   = element_blank(),
          axis.text    = element_text(size = 16, color = "black"),
          axis.title   = element_text(size = 18, color = "black"),
          legend.text  = element_text(size = 14, color = "black"),
          legend.title = element_text(size = 18, color = "black", face = "bold"),
          legend.position = "inside",
          legend.position.inside = c(0.75, 0.08),
          legend.background = element_blank())
}

### Observed vs predicted plot -----
plot_obs_pred <- function(d, lims, y_lab) {
  fit <- lm(value ~ pred_cv, data = d)
  lab <- sprintf("Calibration: y = %.2f + %.2f × pred\nRMSE = %.2f °C",
                 coef(fit)[[1]], coef(fit)[[2]],
                 sqrt(mean((d$value - d$pred_cv)^2, na.rm = TRUE)))
  
  ggplot(d, aes(pred_cv, value)) +
    geom_point(alpha = 0.5) +
    geom_abline(linetype = "dashed") +                                   # 1:1 line
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                colour = "red", fill = "grey80", linewidth = 1) +     # observed ~ predicted
    annotate("text", x = lims[1], y = lims[2], label = lab,
             hjust = 0, vjust = 1, size = 5, lineheight = 1.1) +
    coord_equal(xlim = lims, ylim = lims) +
    labs(x = "Predicted (°C, leave-one-logger-out)", y = y_lab) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text  = element_text(size = 14, color = "black"),
          axis.title = element_text(size = 16, color = "black"))
}

# PROCESSING ###################################################################
## Pair each scene with the closes T3 reading at every logger -----
model_sensors <- c("TMS_T2", "TMS_T3")

### Loggers x sensors with data
loggers_sensors <- logger_summary_composite_f |> 
  filter(sensor_name %in% model_sensors) |> 
  distinct(locality_id, sensor_name)

### Loggers info
logger_info <- logger_summary_composite_f |> 
  filter(sensor_name %in% model_sensors) |> 
  select(logger_id, sensor_name, mat)

### Scene grid with every scene x logger x sensor
# datetime_utc (scene) and datetime (TMS, displayed in Lima time) are the same
# instants, so the rolling join compares them correctly
scene_grid <- all_good_scenes |> 
  mutate(time_join     = datetime_utc,
         scene_time_lima = with_tz(datetime_utc, "America/Lima")) |> 
  cross_join(loggers_sensors)

### Sensors readings
tms_air <- tms_clean_f |> 
  filter(sensor_name %in% model_sensors) |> 
  mutate(time_join = datetime) |> 
  rename(tms_time_lima = datetime)

### Rolling join: nearest T3 reading in time, within each logger
setDT(tms_air)
setDT(scene_grid)

paired_scenes <- tms_air[scene_grid, on = .(locality_id, sensor_name, time_join), roll = "nearest"]

### Keep only within 15 min  (drops scenes outside each logger[s record])
paired_scenes[, gap_min := abs(as.numeric(difftime(tms_time_lima, scene_time_lima, units = "mins")))]
summary(paired_scenes$gap_min)
paired_scenes_f <- paired_scenes[gap_min <= 15]

## Extract LST and indices at each logger ----------------------
### Location tms
location_tms <- tms_clean_f |> 
  filter(sensor_name %in% model_sensors) |> 
  distinct(locality_id, logger_id, longitude, latitude) |> 
  vect(geom = c("longitude", "latitude"), crs = "EPSG:4326")

### Rasters are UTM 18N (EPSG:32618); points are reprojected per scene
lst_df <- imap_dfr(final_scenes, function (r, scene_id) {
  p <- project(location_tms, crs(r))
  bind_cols(tibble(scene_id = scene_id, locality_id = p$locality_id, logger_id = p$logger_id),
            extract(r, p, ID = FALSE))
})


## Final table: one row per scene x logger x sensor and LST--------------
lst_tms_table <- paired_scenes_f |> 
  as_tibble() |> 
  left_join(lst_df, by = join_by(scene_id, locality_id, logger_id)) |> 
  filter(!is.na(lst))

lst_tms_table |> count(logger_id, sensor_name) |> arrange(n) |> print(n = 50)

# ANALYSIS #####################################################################
## Clear (non-masked) LST per logger
lst_df |> 
  group_by(logger_id) |> 
  summarise(n_scenes = n(),
            n_valid  = sum(!is.na(lst)),
            pct_valid = round(100 * n_valid / n_scenes)) |> 
  arrange(n_valid) |> print( n = 100)

## Matched scene-logger pairs per logger
lst_tms_table |> count(logger_id, sensor_name) |> arrange(n) |> print(n = 50)


## Mixed modesl: Sensor air temperature ~ LST + (1|logger_id) + (1|scene_id)  ----------

lst_models_T2 <- fit_lst_models(lst_tms_table, "value", "TMS_T2")
lst_models_T2 |> 
  select(-data, -model, -anova, -r2, -icc, -loo) |> 
  print(width = Inf)

sens_check(lst_models_T2)

lst_models_T3 <- fit_lst_models(lst_tms_table, "value", "TMS_T3")
lst_models_T3 |> 
  select(-data, -model, -anova, -r2, -icc, -loo) |> 
  print(width = Inf)

sens_check(lst_models_T3)


## Model diagnostics (set TRUE to rerun) ----
run_model_qc <- TRUE

if (run_model_qc == TRUE) {
  model_qc(lst_models_T3)
  model_qc(lst_models_T2)
}


# VISUALIZE ####################################################################
## MAT vs LST Scatterplots-----
### TMS labels
lst_labels_T3 <- add_label(lst_models_T3)
lst_labels_T2 <- add_label(lst_models_T2)

### Logger mean T per sensor (point colour)
logger_info <- tms_clean_f |> 
  filter(sensor_name %in% model_sensors) |> 
  summarise(mat = mean(value, na.rm = TRUE), .by = c(logger_id, sensor_name))

col_lims <- range(logger_info$mat)          # same colour scale in both panels

### Scatterplots 
sp_scene_T2 <- scatterplot_scene(lst_labels_T2, logger_info, "Air temperature at 2 cm (°C)",  col_lims)
sp_scene_T3 <- scatterplot_scene(lst_labels_T3, logger_info, "Air temperature at 15 cm (°C)", col_lims)

### Combined figure
sp_scene_all <- (sp_scene_T2 + sp_scene_T3) +
  plot_layout(guides = "collect", axis_titles = "collect_x") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 16))

sp_scene_all

## Observed vs predicted (cross-validation) ----
cv_T2 <- cv_predictions(lst_models_T2)
cv_T3 <- cv_predictions(lst_models_T3)

cv_lims <- range(c(cv_T2$pred_cv, cv_T2$value, cv_T3$pred_cv, cv_T3$value), na.rm = TRUE)

op_T2 <- plot_obs_pred(cv_T2, cv_lims, "Observed air temperature at 2 cm (°C)")
op_T3 <- plot_obs_pred(cv_T3, cv_lims, "Observed air temperature at 15 cm (°C)")

op_all <- (op_T2 + op_T3) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 16))

op_all

logger_info |> 
  pivot_wider(names_from = sensor_name, values_from = mat) |> 
  mutate(diff_T2_T3 = TMS_T2 - TMS_T3) |> 
  arrange(desc(TMS_T2))

# EXPORT #######################################################################
ggsave("results/img/png/lst_airtemp_t2_t3.png", sp_scene_all,
       width = 13, height = 7,   dpi = 300, bg = "white")

ggsave("results/img/pdf/lst_airtemp_t2_t3.pdf", sp_scene_all,
       width = 13, height = 7,   dpi = 300, bg = "white")


ggsave("results/img/png/lst_airtemp_op_t2_t3.png", op_all,
       width = 13, height = 7,   dpi = 300, bg = "white")

ggsave("results/img/pdf/lst_airtemp_op_t2_t3.pdf", op_all,
       width = 13, height = 7,   dpi = 300, bg = "white")

