daynight_models <- map(c("tmean_day", "tmean_night"),
                       \(r) fit_lst_models(logger_summary_composite_lst_f, r, "TMS_T3")) |>
  list_rbind()

daynight_models |>
  filter_out(str_detect(lst_type, "hot")) |>
  select(response, lst_type, intercept, slope, adj.r.squared, pred_r2, pvalue, loo_rmse, n_loggers) |>
  arrange(response, loo_rmse)

## B3. Predict the daytime map: after the other predict() calls -------------------
m_tmean_day <- daynight_models |>
  filter(response == "tmean_day", lst_type == "lst_nearest") |>
  pull(model) |> pluck(1)

tmean_day_map <- predict(lst_r, m_tmean_day)
names(tmean_day_map) <- "tmean_day"

tmean_day_map_masked <- mask_to_model(tmean_day_map, m_tmean_day, lst_r = lst_r)

# Masking check (the calibration LST range can differ from the MAT model if some
# loggers lack 12 months of day data)
range(m_tmean_day$model$lst); range(m_mat$model$lst)
nobs(m_tmean_day); nobs(m_mat)
global(is.na(tmean_day_map_masked) & !is.na(tmean_day_map), "sum")[[1]]

# Difference between the daytime mean and MAT maps (sanity check)
global(tmean_day_map_masked - mat_map_masked, c("min", "mean", "max"), na.rm = TRUE)

## B4. VISUALIZE ------------------------------------------------------------------
lst_daynight_models_labels <- daynight_models |>
  filter(lst_type == "lst_nearest") |>
  mutate(label = sprintf(
    "y = %.2f + %.2f × LST\nadj. R² = %.2f, pred. R² = %.2f\nLOO-RMSE = %.2f °C, p = %s",
    intercept, slope, adj.r.squared, pred_r2, loo_rmse, format.pval(pvalue, digits = 2)))

sp_tmeanday_lst   <- scatterplot_function(lst_daynight_models_labels, "TMS_T3", "lst_nearest", "tmean_day");   sp_tmeanday_lst
sp_tmeannight_lst <- scatterplot_function(lst_daynight_models_labels, "TMS_T3", "lst_nearest", "tmean_night"); sp_tmeannight_lst

daynight_model_tms_lst <- wrap_plots(sp_tmeanday_lst, sp_tmeannight_lst,
                                     tag_level = "new",
                                     axes = "collect_x", axis_titles = "collect_x", guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 16))

### Generic prediction map with loggers (same style as map_mat_loggers) ----
map_pred_loggers <- function(pred_masked, pts, value_col, legend_name) {
  pts  <- pts |> filter(!is.na(.data[[value_col]]))
  lims <- range(c(values(pred_masked, na.rm = TRUE), pts[[value_col]]))
  
  ggplot() +
    geom_spatraster(data = pred_masked) +
    scale_fill_viridis_c(name = legend_name,
                         option = "H", alpha = 0.9,
                         limits = lims,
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
    geom_sf(data = pts, aes(fill = .data[[value_col]]), shape = 21, colour = "black",
            size = 6) +
    geom_text_repel(data = pts,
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
      legend.text     = element_text(size = 14, color = "black", face = "plain"),
      legend.title    = element_text(size = 18, color = "black", face = "bold"),
      legend.position = "inside",
      legend.position.inside = c(0.15, 0.9),
      legend.direction = "horizontal",
      legend.background = element_rect(fill = alpha("white", 0.3), colour = NA),
      legend.margin     = margin(4, 8, 4, 8),
      legend.key = element_blank(),
      legend.spacing.x = unit(1, "cm"))
}

tms_pts_day <- tms_pts |>
  select(logger_id) |>
  inner_join(logger_summary_composite_lst_f |>
               filter(sensor_name == "TMS_T3") |>
               select(logger_id, tmean_day),
             by = "logger_id")

map_tmean_day_loggers <- map_pred_loggers(tmean_day_map_masked, tms_pts_day,
                                          "tmean_day", "Daytime mean T (°C)")
map_tmean_day_loggers
