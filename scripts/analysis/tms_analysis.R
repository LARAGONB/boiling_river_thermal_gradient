################################################################################
# TOMST TMS-4 LOGGERS DATA ANALYSIS
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date: October 17, 2026
#
# Description
# This code analysis the data extracted from the dataloggers using the script
# script/processing/get_tms_data.R
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("tidyverse", "lme4", "patchwork", "ggridges")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
## Data -----
daily <- read_rds("data/processed/tms/daily.rds")
doy <- read_rds("data/processed/tms/doy.rds")
doy_climatology <- read_rds("data/processed/tms/doy_climatology.rds")
monthly <- read_rds("data/processed/tms/monthly.rds")
moy <- read_rds("data/processed/tms/moy.rds")
moy_climatology <- read_rds("data/processed/tms/moy_climatology.rds")
logger_summary_composite_f <- read_rds("data/processed/tms/logger_summary_composite_f.rds")
tms_clean_f <- read_rds("data/processed/tms/tms_clean_f.rds")

## Load functions --------------------------------------------------------------
### Pad year -----
pad_year <- function(df) {
  bind_rows(
    df |> filter(doy == max(doy)) |> mutate(doy = doy - 365),  # Dec before Jan
    df,
    df |> filter(doy == min(doy)) |> mutate(doy = doy + 365)   # Jan after Dec
  )
}

### Plot climatology ----
plot_climatology <- function(sensor_sel,
                             palette    = "RdYlBu",
                             direction  = -1,
                             fill_name  = "Monthly mean temperature (°C)",
                             legend_pos = c(0.2, 0.8),
                             label_col  = "white") {
  
  month_sel       <- moy_climatology |> filter(sensor_name == sensor_sel)
  month_pad       <- pad_year(month_sel)
  logger_band_pad <- logger_band     |> filter(sensor_name == sensor_sel) |> pad_year()
  daily_pad       <- doy_climatology |> filter(sensor_name == sensor_sel) |> pad_year()
  y_lab           <- unique(month_sel$sensor_description)
  
  ggplot() +
    # Within-day variability
    geom_ribbon(data = daily_pad,
                aes(x = doy, ymin = tmean - tsd, ymax = tmean + tsd),
                fill = "grey60") +
    # Middle 50% of loggers
    geom_ribbon(data = logger_band_pad, aes(x = doy, ymin = q25, ymax = q75),
                fill = "grey90", alpha = 0.8) +
    # Landscape mean
    geom_line(data = month_pad, aes(x = doy, y = tmean),
              colour = "black", linewidth = 1) +
    geom_linerange(data = month_sel,
                   aes(x = doy, ymin = tmean - tse_log, ymax = tmean + tse_log, colour = tmean),
                   linewidth = 0.7) +
    geom_point(data = month_sel, aes(x = doy, y = tmean, fill = tmean),
               shape = 21, size = 3.5, colour = "grey20") +
    geom_label(data = filter(month_sel, !is.na(extreme)),
               aes(x = doy, y = tmean, label = signif(tmean, 3), fill = tmean),
               size = 3.5, linewidth = 0, alpha = 0.95, colour = label_col) +
    scale_colour_distiller(palette = palette, direction = direction, name = fill_name) +
    scale_fill_distiller(palette = palette, direction = direction, name = fill_name) +
    scale_x_continuous(breaks = month_breaks, labels = month.abb, expand = c(0, 0)) +
    coord_cartesian(xlim = c(1, 365)) +
    labs(x = NULL, y = y_lab) +
    guides(
      fill = guide_colourbar(
        direction      = "horizontal",
        barheight      = unit(0.5, "cm"),
        barwidth       = unit(5, "cm"),
        title.position = "top",
        ticks.colour   = "black"),
      colour = "none") +
    theme_bw() +
    theme(
      panel.border = element_rect(colour = "black"),
      panel.grid = element_blank(),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10, face = "bold", colour = "black"),
      legend.position = "inside",
      legend.position.inside = legend_pos,
      legend.direction = "horizontal",
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 11))
}

### Density plots --------
theme_ridges_br <- theme_bw() +
  theme(
    panel.grid      = element_blank(),
    panel.border = element_blank(),
    axis.line.x  = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.y = element_blank(),
    axis.text       = element_text(size = 16, colour = "black"),
    axis.title      = element_text(size = 20, colour = "black"),
    legend.text     = element_text(size = 14, colour = "black"),
    legend.title    = element_text(size = 18, colour = "black", face = "bold"),
    legend.position = "inside",
    legend.position.inside = c(0.9, 0.95),
    legend.direction  = "horizontal",
    legend.background = element_blank(),
    legend.key        = element_blank())

plot_ridges <- function(var, x_lab) {
  ggplot(daily_mapped, aes(x = {{ var }}, y = logger_id, fill = mat)) +
    geom_density_ridges(scale = 0.9, rel_min_height = 0.01,
                        colour = "white", linewidth = 0.3,
                        quantile_lines = TRUE, quantiles = 2) +
    scale_fill_viridis_c(name = "Logger MAT (°C)", option = "H",
                         limits = mat_lims,
                         guide = guide_colorbar(title.position = "top",
                                                barwidth = unit(5, "cm"),
                                                barheight = unit(0.4, "cm"))) +
    labs(x = x_lab, y = NULL) +
    theme_ridges_br
}

### Monthly plots -----------
plot_moy_all <- function(sensor_sel, lims = mat_lims, y_lims = c(20, 42)) {
  
  df <- moy |> 
    filter(sensor_name == sensor_sel) |> 
    left_join(summary_tms |> distinct(logger_id, mat),   # <- changed
              by = "logger_id") |> 
    transmute(logger_id, month, mat,
              tmax_value  = moy_tmax,  tmax_sd  = moy_tmax_sd,
              tmean_value = moy_tmean, tmean_sd = moy_tsd_y,
              tmin_value  = moy_tmin,  tmin_sd  = moy_tmin_sd) |> 
    pivot_longer(-c(logger_id, month, mat),
                 names_to = c("var", ".value"), names_sep = "_") |> 
    mutate(var = factor(var, levels = c("tmax", "tmean", "tmin"),
                        labels = c("Mean daily max", "Mean", "Mean daily min")))
  
  ggplot(df, aes(month, value, group = logger_id)) +
    geom_ribbon(aes(ymin = value - sd, ymax = value + sd, fill = mat),
                alpha = 0.15, colour = NA) +
    geom_line(aes(colour = mat), linewidth = 0.6) +
    geom_point(aes(colour = mat), size = 1) +
    scale_colour_viridis_c(name = "Logger air MAT (°C)", option = "H", limits = lims,
                           aesthetics = c("colour", "fill"),
                           guide = guide_colourbar(title.position = "top",
                                                   barwidth = unit(6, "cm"),
                                                   barheight = unit(0.4, "cm"))) +
    scale_x_continuous(breaks = 1:12, labels = month.abb) +
    scale_y_continuous(limits = y_lims, breaks = seq(20, 40, 5)) +
    facet_wrap(~ var, ncol = 1, scales = "fixed") +
    labs(x = NULL, y = unique(moy$sensor_description[moy$sensor_name == sensor_sel])) +
    theme_bw() +
    theme(panel.grid       = element_blank(),
          panel.border     = element_rect(colour = "black"),
          strip.background = element_rect(fill = "grey80", color = "black", linewidth = 0.5),
          strip.text       = element_text(face = "bold", hjust = 0, size = 16),
          axis.text.x     = element_text(size = 16, color = "black", angle = 45,  vjust = 1, hjust = 1),
          axis.text.y     = element_text(size = 16, color = "black"),
          axis.title.y    = element_text(size = 20, hjust = 0.5, vjust = 0.5, color = "black", margin = margin(r = 10)),
          axis.title.x    = element_text(size = 20, color = "black"),
          legend.text     = element_text(size = 14, color = "black", face = "plain"),
          legend.title    = element_text(size = 18, color = "black", face = "bold"),
          legend.position  = "bottom")
}
# PROCESSING ###################################################################
## Table 1 ----
### Absolute range
tms_clean_f  |> 
  group_by(sensor_name) |> 
  summarise(mean = mean(value), min = min(value), max = max(value), 
            range = max(value) - min(value))

### coldest/hottest/warmest/driest

moy_climatology |> filter(!is.na(extreme)) 

### Mean annual  table 1
logger_summary_composite_f |> 
  group_by(sensor_name) |> 
  summarise(mean = mean(mat), min_mat = min(mat), max_mat = max(mat), range = max(mat) - min(mat))

### Mean annual, mean daily min. mean daily max table 1
logger_summary_composite_f |> 
  filter(sensor_name %in% c("TMS_T1", "TMS_T2", "TMS_T3", "VWC_moisture")) |> 
  group_by(sensor_name) |> 
  summarise(across(c(mat, tmin_avg, tmax_avg, dtr),
                   list(mean = mean, min = min, max = max),
                   .names = "{.col}_{.fn}")) |> 
  print(width = Inf)

## Distance to the river ----
logger_summary_composite_f |> 
  distinct(logger_id, river_distance) |> 
  filter(!is.na(river_distance)) |> 
  summarise(mean = mean(river_distance), min_mat = min(river_distance), 
            max_mat = max(river_distance), range = max(river_distance) - min(river_distance))


## TMS Specific Summary -----
sensor_sel <- "TMS_T3"
summary_tms <- logger_summary_composite_f |> 
  filter(sensor_name == sensor_sel) |> 
  select(logger_id, mat)

hottest <- summary_tms |> slice_max(mat, n = 3) |> pull(logger_id)

## Variabilty within loggers -----
var_day <- daily |> 
  filter(sensor_name == sensor_sel) |> 
  summarise(within_day_dtr = mean(dtr),
            within_day_sd  = mean(tsd), .by = logger_id)

var_daytoday <- daily |> 
  filter(sensor_name == sensor_sel) |> 
  semi_join(monthly, by = join_by(logger_id, sensor_name, year, month)) |> 
  mutate(anom = tmean - mean(tmean), .by = c(logger_id, year, month)) |> 
  summarise(day_to_day_sd = sd(anom), .by = logger_id)

var_season <- moy |> 
  filter(sensor_name == sensor_sel) |> 
  summarise(seasonal_sd  = sd(moy_tmean),
            seasonal_amp = max(moy_tmean) - min(moy_tmean),
            n_months     = n(), .by = logger_id) |> 
  filter(n_months == 12)

var_interannual <- moy |> 
  filter(sensor_name == sensor_sel, n_years >= 2) |> 
  summarise(interannual_sd = mean(moy_tsd_y),
            n_months_2yr   = n(),
            min_years      = min(n_years), .by = logger_id)

logger_variability <- var_day |> 
  left_join(var_daytoday,    by = "logger_id") |> 
  left_join(var_season,      by = "logger_id") |> 
  left_join(var_interannual, by = "logger_id") |> 
  left_join(summary_tms,     by = "logger_id") |>   # adds MAT
  arrange(desc(within_day_dtr))

logger_variability |> 
  print(n = 50)

## Logger band -----
logger_band <- moy |>
  mutate(doy = yday(make_date(2023, month, 15))) |> 
  group_by(sensor_name, sensor_description, month, doy) |>
  summarise(q25 = quantile(moy_tmean, 0.25),
            q75 = quantile(moy_tmean, 0.75),
            lo  = min(moy_tmean),
            hi  = max(moy_tmean), .groups = "drop")

## Hot vs other loggers ------
tms_clean_f_zones <- tms_clean_f |> 
  mutate(
    zone = if_else(logger_id %in% hottest, "Hot", "Other"),
    hour = hour(datetime) + minute(datetime) / 60,
    season = if_else(month %in% 5:10, "Dry", "Wet"))

average_logger_tms_cf <- tms_clean_f_zones |> 
  group_by(season, zone, logger_id, sensor_name, hour) |> 
  summarise(t = mean(value, na.rm = TRUE), .groups = "drop") |> 
  mutate(sensor = recode(sensor_name,
                         TMS_T1 = "Soil (−6 cm)",
                         TMS_T2 = "Air +2 cm",
                         TMS_T3 = "Air +15 cm"),
         sensor = factor(sensor, levels = c("Soil (−6 cm)", "Air +2 cm", "Air +15 cm")))


average_zone_tms_cf <- average_logger_tms_cf |> 
  filter(!sensor_name %in% c("TMS_moist", "VWC_moisture", "Thermo_T")) |> 
  group_by(season, zone, sensor, sensor_name, hour) |> 
  summarise(mean = mean(t), se = sd(t) / sqrt(n()), n = n(),
            .groups = "drop") 

# ANALYSIS #####################################################################
## Analysis of variance for loggers
loggers_vp <- daily |> 
  filter(sensor_name == sensor_sel) |> 
  semi_join(logger_summary_composite_f |> filter(sensor_name == sensor_sel),
            by = "logger_id") |> 
  summarise(n_years = n_distinct(year), n_months = n_distinct(month), .by = logger_id) |> 
  filter(n_years >= 2, n_months == 12) |> 
  pull(logger_id)

vp <- daily |> 
  filter(sensor_name == sensor_sel, logger_id %in% loggers_vp) |> 
  nest(.by = logger_id) |> 
  mutate(fit = map(data, \(d) lmer(tmean ~ 1 + (1 | month) + (1 | year) + (1 | year:month), data = d)),
         vc  = map(fit, \(m) as_tibble(VarCorr(m)) |> select(grp, vcov)),
         within_day = map_dbl(data, \(d) mean(d$tsd^2))) |> 
  select(logger_id, vc, within_day) |> 
  unnest(vc) |> 
  pivot_wider(names_from = grp, values_from = vcov)

vp |> 
  arrange(desc(within_day)) |> 
  print(n = 50)

vp_long <- vp |> 
  rename(seasonal = month, interannual = year,
         month_anomaly = `year:month`, day_to_day = Residual) |> 
  pivot_longer(-logger_id, names_to = "source", values_to = "variance") |> 
  mutate(proportion = 100 * variance / sum(variance), .by = logger_id) |> 
  left_join(logger_summary_composite_f |> 
              filter(sensor_name == sensor_sel) |> 
              select(logger_id, mat),
            by = "logger_id") |> 
  mutate(
    logger_id = fct_reorder(logger_id, mat),
    source = factor(source,
                    levels = c("interannual", "month_anomaly", "seasonal",
                               "day_to_day", "within_day"),
                    labels = c("Between years", "Month × year", "Seasonal",
                               "Day to day", "Within day")))


vp_long |> group_by(source) |>  summarise(mean = mean(proportion))
vp_long |> slice_max(variance, n = 10)

## Correlation between MAT and variability ----
### Including all loggers
logger_variability |> 
  select(mat, within_day_dtr, within_day_sd, day_to_day_sd, seasonal_sd, interannual_sd) |> 
  pivot_longer(-mat, names_to = "metric") |> 
  summarise(spearman_rho = cor(mat, value, method = "spearman", use = "complete.obs"),
            p = cor.test(mat, value, method = "spearman", exact = FALSE)$p.value,
            .by = metric)

## Excluding the hottest loggers ----
logger_variability |> 
  filter(!logger_id %in% hottest) |> 
  select(mat, within_day_dtr, within_day_sd, day_to_day_sd, seasonal_sd, interannual_sd) |> 
  pivot_longer(-mat, names_to = "metric") |> 
  summarise(spearman_rho = cor(mat, value, method = "spearman", use = "complete.obs"),
            p = cor.test(mat, value, method = "spearman", exact = FALSE)$p.value,
            .by = metric)

## MAT vs DTR (composite, T3) ----
mat_dtr <- logger_summary_composite_f |> 
  filter(sensor_name == sensor_sel)

cor.test(mat_dtr$mat, mat_dtr$dtr, method = "spearman", exact = FALSE)

mat_dtr_nohot <- mat_dtr |> filter(!logger_id %in% hottest)
cor.test(mat_dtr_nohot$mat, mat_dtr_nohot$dtr, method = "spearman", exact = FALSE)


## Between-logger SD by month (T3) ----
between_logger_sd <- moy |> 
  filter(sensor_name == sensor_sel) |> 
  summarise(between_sd = sd(moy_tmean),
            n_loggers  = n(), .by = month) |> 
  arrange(month)

between_logger_sd

# VISUALIZE ####################################################################
## Proportion of variaance within sensors
vp_labels <- vp_long |> 
  summarise(total_sd = sqrt(sum(variance)), mat = first(mat), .by = logger_id)

perc_plot_loggers <- ggplot(vp_long, aes(x = proportion, y = logger_id, fill = source)) +
  geom_col(position = "stack", width = 0.8) +
  geom_text(data = vp_labels,
            aes(x = 102, y = logger_id,
                label = paste0(sprintf("%.1f", mat), " (", sprintf("%.1f", total_sd), ")")),
            hjust = 0, size = 4, inherit.aes = FALSE) +
  scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, by = 20), expand = c(0, 0)) +
  scale_fill_manual(values = c("Between years" = "#2c3e50",
                               "Month × year"  = "#5d6d7e",
                               "Seasonal"      = "#2e86c1",
                               "Day to day"    = "#85c1e9",
                               "Within day"    = "#f5b041")) +
  labs(x = "Percentage (%) of total variance", y = NULL, fill = NULL) +
  # guides(fill = guide_legend(ncol = 1, reverse = TRUE)) +
  guides(fill = guide_legend(nrow = 1, reverse = TRUE)) +
  theme_classic(base_size = 16) +
  theme(axis.text       = element_text(size = 14, colour = "black"),
        axis.ticks.y    = element_blank(),
        legend.position = "right",
        legend.direction = "horizontal",
        plot.margin     = unit(c(0.5, 0.5, 0.5, 0.5), "cm")); perc_plot_loggers

## Variance plot
vp_labels <- vp_long |> 
  summarise(total_var = sum(variance),
            total_sd  = sqrt(total_var),
            mat       = first(mat), .by = logger_id)

x_max <- max(vp_labels$total_var)

perc_plot_loggers_var <- ggplot(vp_long, aes(x = variance, y = logger_id, fill = source)) +
  geom_col(position = "stack", width = 0.8) +
  geom_text(data = vp_labels,
            aes(x = total_var + 0.02 * x_max, y = logger_id,
                label = paste0(sprintf("%.1f", mat), " (", sprintf("%.1f", total_sd), ")")),
            hjust = 0, size = 4, inherit.aes = FALSE) +
  scale_x_continuous(limits = c(0, x_max * 1.25),
                     breaks = scales::breaks_pretty(n = 5),
                     expand = c(0, 0)) +
  scale_fill_manual(values = c("Between years" = "#2c3e50",
                               "Month × year"  = "#5d6d7e",
                               "Seasonal"      = "#2e86c1",
                               "Day to day"    = "#85c1e9",
                               "Within day"    = "#f5b041")) +
  labs(x = "Variance (°C²)", y = NULL, fill = NULL) +
  guides(fill = guide_legend(nrow = 1, reverse = TRUE)) +
  # guides(fill = guide_legend(ncol = 1, reverse = TRUE)) +
  theme_classic(base_size = 16) +
  theme(axis.text       = element_text(size = 14, colour = "black"),
        axis.ticks.y    = element_blank(),
        legend.position = "right",
        legend.direction = "horizontal",
        plot.margin     = unit(c(0.5, 0.5, 0.5, 0.5), "cm")); perc_plot_loggers_var


variance_plot <- perc_plot_loggers + perc_plot_loggers_var +
  plot_layout(guides='collect') +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position='bottom',
        plot.tag = element_text(face = "bold", size = 14))

## Average daily and montly variation across years ---------------
month_breaks <- yday(make_date(2023, 1:12, 1))

tms_1 <- plot_climatology("TMS_T1")
tms_2 <- plot_climatology("TMS_T2")
tms_3 <- plot_climatology("TMS_T3")
vwc   <- plot_climatology("VWC_moisture",
                          palette    = "YlGnBu",
                          direction  = 1,
                          fill_name  = "Monthly VWC (proportion)",
                          legend_pos = c(0.8, 0.8),
                          label_col  = "grey50")


summary_tms_plot <- tms_1 / tms_2 / tms_3 / vwc + plot_layout(axes = "collect_x") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & 
  theme(
        plot.tag = element_text(face = "bold", size = 12))

## Density plots ------------
mat_lims <- summary_tms |> 
  pull(mat) |> 
  range(na.rm = TRUE)

daily_mapped <- daily |> 
  filter(sensor_name %in% sensor_sel) |> 
  left_join(summary_tms,
            by = join_by("logger_id")) |> 
  mutate(logger_id = fct_reorder(logger_id, mat, .desc = TRUE))

ridge_dtr   <- plot_ridges(dtr,   "Diurnal temperature range (°C)"); ridge_dtr
ridge_tmean <- plot_ridges(tmean, "Daily mean air temperature (°C)"); ridge_tmean

ridge_tmin   <- plot_ridges(tmin,   "Daily min air temperature (°C)"); ridge_tmin
ridge_tmax <- plot_ridges(tmax, "Daily max air temperature (°C)"); ridge_tmax


ridge_all_p <- ridge_tmean + ridge_dtr + ridge_tmin + ridge_tmax +
  plot_layout(guides='collect') +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position='bottom',
        plot.tag = element_text(face = "bold", size = 14))


## Monthly plots ---------
moy_all_p_t1 <- plot_moy_all("TMS_T1"); moy_all_p_t1
moy_all_p_t2 <- plot_moy_all("TMS_T2"); moy_all_p_t2
moy_all_p_t3 <- plot_moy_all("TMS_T3"); moy_all_p_t3
moy_all_p_vwc <- plot_moy_all("VWC_moisture"); moy_all_p_vwc

moy_all_p_2 <- moy_all_p_t1 + moy_all_p_t2 + moy_all_p_t3 + plot_layout(guides='collect') +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position='bottom',
        plot.tag = element_text(face = "bold", size = 16))

## Hot vs other loggers -----
hot_other_p <- ggplot(average_zone_tms_cf, aes(hour, mean, colour = sensor, fill = sensor)) +
  geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_grid(season ~ zone) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  scale_colour_manual(values = c("Soil (−6 cm)" = "#8c510a",
                                 "Air +2 cm"    = "#ffb000",
                                 "Air +15 cm"   = "#dc267f"),
                      aesthetics = c("colour", "fill")) +
  labs(x = "Hour of day (local time)", y = "Temperature (°C)",
       colour = NULL, fill = NULL) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(color = "grey80"),
    strip.text = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 12, color = "black"),
    legend.position = "bottom")


# EXPORT #######################################################################
## Tables
write_rds(logger_variability, "data/processed/tms/logger_variability.rds")
write_rds(vp_long,            "data/processed/tms/variance_partition.rds")

## Figures ----
### Climatology -----
ggsave("results/img/png/summary_tms_plot.png", summary_tms_plot,
       width = 7, height = 12, dpi = 300, bg = "white")

ggsave("results/img/pdf/summary_tms_plot.pdf", summary_tms_plot,
       width = 7, height = 12, dpi = 300, bg = "white")

### Ridges plots ----
ggsave("results/img/png/ridge_dtr.png", ridge_dtr,
       width = 12, height = 12, dpi = 300, bg = "white")
ggsave("results/img/png/ridge_tmean.png", ridge_tmean,
       width = 12, height = 12, dpi = 300, bg = "white")
ggsave("results/img/png/ridge_tmin.png", ridge_tmin,
       width = 12, height = 12, dpi = 300, bg = "white")
ggsave("results/img/png/ridge_tmax.png", ridge_tmax,
       width = 12, height = 12, dpi = 300, bg = "white")

ggsave("results/img/png/ridge_all_p.png", ridge_all_p,
       width = 14, height = 14, dpi = 300, bg = "white")


ggsave("results/img/pdf/ridge_dtr.pdf", ridge_dtr,
       width = 12, height = 12, dpi = 300, bg = "white")
ggsave("results/img/pdf/ridge_tmean.pdf", ridge_tmean,
       width = 12, height = 12, dpi = 300, bg = "white")
ggsave("results/img/pdf/ridge_tmin.pdf", ridge_tmin,
       width = 12, height = 12, dpi = 300, bg = "white")
ggsave("results/img/pdf/ridge_tmax.pdf", ridge_tmax,
       width = 12, height = 12, dpi = 300, bg = "white")

ggsave("results/img/pdf/ridge_all_p.pdf", ridge_all_p,
       width = 14, height = 14, dpi = 300, bg = "white")

### Monthly plots -----
ggsave("results/img/png/moy_all_p_t1.png", moy_all_p_t1,
       width = 8, height = 12, dpi = 300, bg = "white")
ggsave("results/img/png/moy_all_p_t3.png", moy_all_p_t3,
       width = 8, height = 12, dpi = 300, bg = "white")

ggsave("results/img/png/moy_all_p_2.png", moy_all_p_2,
       width = 16, height = 12, dpi = 300, bg = "white")


ggsave("results/img/pdf/moy_all_p_t1.pdf", moy_all_p_t1,
       width = 8, height = 12, dpi = 300, bg = "white")
ggsave("results/img/pdf/moy_all_p_t3.pdf", moy_all_p_t3,
       width = 8, height = 12, dpi = 300, bg = "white")

ggsave("results/img/pdf/moy_all_p_2.pdf", moy_all_p_2,
       width = 16, height = 12, dpi = 300, bg = "white")

## Loggers variability ----
ggsave("results/img/png/variance_plot.png", variance_plot,
       width = 12, height = 8, dpi = 300, bg = "white")

ggsave("results/img/pdf/variance_plot.pdf", variance_plot,
       width = 12, height = 8, dpi = 300, bg = "white")


## Hot vs other
ggsave("results/img/png/hot_other_p.png", hot_other_p,
       width = 7, height = 7, dpi = 300, bg = "white")

ggsave("results/img/pdf/hot_other_p.pdf", hot_other_p,
       width = 7, height = 7, dpi = 300, bg = "white")

