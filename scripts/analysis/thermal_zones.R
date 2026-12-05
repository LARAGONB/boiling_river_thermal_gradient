################################################################################
# CLUSTER ANALYSIS FOR THERMAL ANALYSIS
################################################################################
#
# Lina Marcela Aragón Baquero
# linamaragonb@gmail.com
# Date: November 3, 2026
#
# Description: 
#
################################################################################
#
# SET UP #######################################################################
### Load packages ---------------------------------------------------------------
pkgs <- c("tidyverse", "terra", "tidyterra", "FactoMineR", "ggnewscale",
          "factoextra", "cluster", "flextable", "patchwork",
          "ggdendro", "ggrepel", "sf", "ggspatial")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data --------------------------------------------------------------------
mat_map_masked <- rast("data/processed/mat_map_2021-2026.tif")
logger_summary_composite_lst_f <- read_rds("data/processed/tms/logger_summary_composite_lst_f.rds")
tms_sf <- read_sf("data/processed/tms_sf.gpkg")

## Load functions ---------------------------------------------------------------
name_zones <- function(df, col) {
  ord <- df |>
    group_by({{ col }}) |> 
    summarise(m = mean(mat_air)) |> 
    arrange(m) |> 
    pull({{ col }})
  factor(pull(df, {{ col }}), levels = ord, labels = zone_labs)
}

# PROCESSING ###################################################################
## Create table for analysis --------
air_variables <- logger_summary_composite_lst_f |> 
  filter(sensor_name %in% "TMS_T3") |> 
  select(locality_id, logger_id, mat_air = mat, tmin_avg, tmax_avg)

soil_variables <- logger_summary_composite_lst_f |> 
  filter(sensor_name %in% "TMS_T1") |> 
  select(locality_id, logger_id, mat_soil = mat)

vwc_variables <- logger_summary_composite_lst_f |> 
  filter(sensor_name %in% "VWC_moisture") |> 
  select(locality_id, logger_id, vwc = mat)

final_table <- air_variables |> 
  left_join(soil_variables, by = join_by(locality_id, logger_id)) |> 
  left_join(vwc_variables, by = join_by(locality_id, logger_id))

## Scale microclimate data -----------
scale_data <- final_table |> 
  select(-c(locality_id, logger_id)) |> 
  scale()
rownames(scale_data) <- final_table$logger_id

scale_temp_data <- scale_data[, !colnames(scale_data) %in% c('vwc')]

# ANALYSIS #####################################################################
## TEMP VARIABLES ----
### Diagnose ----
#### HCA ---------
distance_matrix_temp <- dist(scale_temp_data)
ward_temp <- hclust(distance_matrix_temp, "ward.D2")
complete_temp <- hclust(distance_matrix_temp, "complete")
cor(distance_matrix_temp, cophenetic(ward_temp))
cor(distance_matrix_temp, cophenetic(complete_temp))

#### PCA (FactoMineR so HCP works) ----
pca_temp <- PCA(scale_temp_data, ncp = 4, graph = FALSE)
fviz_screeplot(pca_temp); fviz_pca_biplot(pca_temp, repel = TRUE)
pca_temp$eig
pca_temp$var$contrib
pca_temp$var$cos2

#### HCA + k-mean consolidation ----
hcpc_tdiag <- HCPC(pca_temp, nb.clust = -1, consol  = TRUE, graph = FALSE)
hcpc_tdiag$call$t$nb.clust        # k chosen
hcpc_tdiag$data.clust$clust       # cluster per logger
fviz_cluster(hcpc_tdiag, repel = TRUE)

# which loggers are in each cluster (with the variables that matter)
final_table |>
  mutate(hcpc = hcpc_tdiag$data.clust$clust,
         ward3 = cutree(ward_temp, 3),
         pc1 = pca_temp$ind$coord[, 1]) |>
  arrange(desc(mat_air)) |>
  select(logger_id, hcpc, ward3, pc1, mat_air, tmin_avg, tmax_avg) |>
  print(n = 30)

# do Ward and HCPC agree?
table(ward = cutree(ward_temp, 3), hcpc = hcpc_tdiag$data.clust$clust)

# redundancy and PC1 direction
round(cor(scale_temp_data), 2)
round(pca_temp$var$coord[, 1], 2)

#### Choose k ----
fviz_nbclust(scale_temp_data, kmeans, method = "wss")
fviz_nbclust(scale_temp_data, hcut, hc_method = "ward.D2", method = "wss")
fviz_nbclust(scale_temp_data, hcut, hc_method = "ward.D2", method = "silhouette")

#### Silhouette by k, and the gap statistic ----
sapply(2:7, function(k) mean(silhouette(cutree(ward_temp, k), distance_matrix_temp)[, "sil_width"]))
set.seed(4321)
fviz_nbclust(scale_temp_data, hcut, hc_method = "ward.D2", method = "gap_stat", nboot = 500, k.max = 6)

### Final analysis ----
k_final <- 3   # chosen from silhouette, elbow and gap criteria

hcpc_temp <- HCPC(pca_temp, nb.clust = k_final, graph = FALSE)
set.seed(4321)
km_temp <- kmeans(scale_temp_data, centers = k_final, nstart = 50)
table(hcpc = hcpc_temp$data.clust$clust, kmeans = km_temp$cluster)
table(ward = cutree(ward_temp, k_final), hcpc = hcpc_temp$data.clust$clust)

### Final table ----
final_table_cl <- final_table |>
  mutate(pc1 = pca_temp$ind$coord[, 1],
         pc2 = pca_temp$ind$coord[, 2],
         cluster = hcpc_temp$data.clust$clust,
         ward_cl = factor(cutree(ward_temp, k_final)))

zone_labs <- c("Cool", "Warm", "Hot")

final_table_cl <- final_table_cl |> 
  mutate(zone = name_zones(final_table_cl, cluster),
         ward_zone = name_zones(final_table_cl, ward_cl))

table(hcpc = final_table_cl$zone, ward = final_table_cl$ward_zone)

#### Silhouette for the final HCPC zones
sil_zone <- silhouette(as.integer(final_table_cl$zone), distance_matrix_temp)
sil_df_zone <- final_table_cl |> 
  mutate(sil = sil_zone[, "sil_width"],
         neighbor_zone = levels(zone)[sil_zone[, "neighbor"]]) |> 
  select(logger_id, zone, ward_zone, sil, neighbor_zone) |> 
  arrange(sil)

sil_df_zone |>  print(n = 30)

sil_df_zone |> filter(zone != ward_zone)

sil_df_zone |> group_by(zone) |> summarise(n = n(), mean_sil = mean(sil))
mean(sil_df_zone$sil)


## Ward zone
sil_ward <- silhouette(as.integer(final_table_cl$ward_zone), distance_matrix_temp)

sil_df_ward_zone <- final_table_cl |> 
  mutate(sil = sil_ward[, "sil_width"],
         neighbor_ward_zone = levels(ward_zone)[sil_ward[, "neighbor"]]) |> 
  select(logger_id, ward_zone, sil, neighbor_ward_zone) |> 
  arrange(sil)

sil_df_ward_zone |>  print(n = 30)
sil_df_ward_zone |> group_by(ward_zone) |> summarise(n = n(), mean_sil = mean(sil))
mean(sil_df_ward_zone$sil)

### Hulls
hulls <- final_table_cl |> group_by(ward_zone) |> slice(chull(pc1, pc2))

### Loadings
load <- as_tibble(pca_temp$var$coord[, 1:2], rownames = "variable") |>
  rename(l1 = Dim.1, l2 = Dim.2) |> 
  mutate(label = case_when(variable == "mat_air" ~ "air MAT",
                           variable == "tmin_avg" ~ "Tmin",
                           variable == "tmax_avg" ~ "Tmax",
                           variable == "mat_soil" ~ "soil MAT"))
arrow_scale <- max(abs(final_table_cl$pc1)) * 0.8  

### Dendrogram data
dendro_data_ward  <- dendro_data(ward_temp)
dendro_labs_ward <- dendro_data_ward$labels |> 
  left_join(final_table_cl |> 
              select(label = logger_id, ward_zone), by = "label")
cut_h <- mean(rev(ward_temp$height)[(k_final - 1):k_final])
cut_h2 <- mean(rev(ward_temp$height)[1:2])

## MAPS -------------
### MAP with three zones --------------
zones_map <- final_table_cl |> 
  left_join(logger_summary_composite_lst_f |> 
              filter(sensor_name == "TMS_T3") |> 
              select(logger_id, lst_nearest, mat_fitted, mat_loo_pred),
            by = join_by(logger_id))

# Fitted MAT separates the zones?
zones_map |> 
  group_by(ward_zone) |> 
  summarise(across(c(lst_nearest, mat_fitted:mat_loo_pred), 
                   list(mean = mean, min = min, max = max)))

# Breaks
zoning <- zones_map |> 
  group_by(ward_zone) |> 
  summarise(m = mean(mat_fitted)) |> 
  arrange(m)

breaks <- head(zoning$m, -1) + diff(zoning$m) / 2

zones_map_f <- zones_map |> 
  mutate(zone_pred = cut(mat_loo_pred, c(-Inf, breaks, Inf), labels = levels(ward_zone))) 

# Inconsistencies
table(true = zones_map_f$ward_zone, map = zones_map_f$zone_pred)
mean(zones_map_f$zone_pred == zones_map_f$ward_zone)

zones_map_f |> 
  count(ward_zone)

zones_map_f |> 
  count(zone_pred)

# Raster classification
raster_cl <- cbind(c(-Inf, breaks), c(breaks, Inf), 1:length(levels(zones_map_f$ward_zone)))

map_cl <- classify(mat_map_masked, raster_cl, include.lowest = TRUE)
levels(map_cl) <- data.frame(ID = 1:3, zone = levels(zones_map$ward_zone))

freq(map_cl) |> mutate(pct = 100 * count / sum(count))

plot(map_cl)

### Map with two zones ----
hot_thr <- breaks[2]

map_hot <- classify(mat_map_masked,
                    cbind(c(-Inf, hot_thr), c(hot_thr, Inf), 1:2),
                    include.lowest = TRUE)

levels(map_hot) <- data.frame(ID = 1:2, zone = c("Non-hot", "Hot"))
freq(map_hot) |> mutate(pct = 100 * count / sum(count))

plot(map_hot)

### sensitivity around LOO-RMSE ----
rmse <- 0.62
sapply(hot_thr + c(-rmse, 0, rmse), \(t) mean(values(mat_map_masked) > t, na.rm = TRUE))

## TMS SF with zones ----
tms_sf_f <- tms_sf |>
  filter(sensor_name %in% "TMS_T3") |> 
  left_join(zones_map_f |> select(locality_id, logger_id, zone, ward_zone, zone_pred),
            by = join_by(locality_id, logger_id))

### Are there differences in predicted MAT between zones -----
kruskal.test(mat_loo_pred ~ ward_zone, data = zones_map_f)

pairwise.wilcox.test(zones_map_f$mat_loo_pred, zones_map_f$ward_zone,
                     p.adjust.method = "holm")


# VISUALIZE ####################################################################
zone_cols <- c(Cool = "#648FFF99", Warm = "#FFB00099", Hot = "#DC267F99")
points_cols <- c(Cool = "#648FFF", Warm = "#FFB000", Hot = "#DC267F")

pc_lab <- paste0("PC", 1:2, " (", round(pca_temp$eig[1:2, 2], 1), "%)")

## Cluster plot on PC1 vs PC2
fviz_cluster(hcpc_temp, repel = TRUE, show.clust.cent = TRUE,
             ellipse.type = "convex", main = "Thermal zones (k = 3)")

## Dendrogram cut at 3 groups
fviz_dend(ward_temp, k = k_final, rect = TRUE, cex = 0.7,
          main = "Ward clustering of loggers")

## PCA biplot colored by zone
fviz_pca_biplot(pca_temp, repel = TRUE,
                col.ind = hcpc_temp$data.clust$clust,
                addEllipses = TRUE, legend.title = "Cluster")


## Cluster plot (PC1 vs PC2) -----
p_clust <- ggplot(final_table_cl , aes(pc1, pc2, colour = ward_zone, fill = ward_zone)) +
  geom_polygon(data = hulls, alpha = 0.15, linewidth = 0.4) +
  geom_point(size = 4) +
  ggrepel::geom_text_repel(aes(label = logger_id), size = 4,
                           show.legend = FALSE, max.overlaps = Inf) +
  scale_colour_manual(values = points_cols) +
  scale_fill_manual(values = points_cols) +
  labs(x = pc_lab[1], y = pc_lab[2], colour = "Zone", fill = "Zone") +
  # coord_fixed() +
  theme_bw(base_size = 12) +
  theme(
    panel.grid      = element_blank(),
    axis.text.x     = element_text(size = 16, color = "black"),
    axis.text.y     = element_text(size = 16, color = "black"),
    axis.title.y    = element_text(size = 18, hjust = 0.5, vjust = 0.5, color = "black"),
    axis.title.x    = element_text(size = 18, color = "black"),
    legend.text     = element_text(size = 14, color = "black", face = "plain"),
    legend.title    = element_text(size = 18, color = "black", face = "bold"),
    legend.background = element_blank())

p_clust

## Biplot with variable arrows -----------------------------------------------
p_bi <- p_clust +
  geom_segment(data = load, inherit.aes = FALSE,
               aes(x = 0, y = 0, xend = l1 * arrow_scale, yend = l2 * arrow_scale),
               arrow = arrow(length = unit(0.2, "cm")), colour = "grey40") +
  geom_text_repel(data = load, inherit.aes = FALSE,
                           aes(l1 * arrow_scale, l2 * arrow_scale, label = label),
                           colour = "black", fontface = "italic", size = 5) +
  theme(
    panel.grid      = element_blank(),
    axis.text.x     = element_text(size = 16, color = "black"),
    axis.text.y     = element_text(size = 16, color = "black"),
    axis.title.y    = element_text(size = 18, hjust = 0.5, vjust = 0.5, color = "black"),
    axis.title.x    = element_text(size = 18, color = "black"),
    legend.location = "inside",
    legend.position = c(0.1,0.9),
    legend.text     = element_text(size = 14, color = "black", face = "plain"),
    legend.title    = element_text(size = 18, color = "black", face = "bold"),
    legend.background = element_blank())

p_bi

## Dendrogram ----------------------------------------------------------------
p_dend <- ggplot() +
  geom_segment(data = segment(dendro_data_ward), aes(x, y, xend = xend, yend = yend),
               colour = "black") +
  geom_hline(yintercept = cut_h, linetype = "dashed", colour = "grey10") +
  geom_hline(yintercept = cut_h2, linetype = "dotdash", colour = "grey60") +
  geom_text(data = dendro_labs_ward, aes(x, y, label = label, colour = ward_zone),
            hjust = 1, angle = 90, size = 5, nudge_y = -0.05,
            show.legend = FALSE) +
  scale_colour_manual(values = points_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  labs(x = NULL, y = "Ward height", colour = "Zone") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.y     = element_text(size = 16, color = "black"),
        axis.text.x = element_blank(), 
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        axis.title.y    = element_text(size = 18, hjust = 0.5, vjust = 0.5, color = "black"),
        axis.title.x    = element_text(size = 18, color = "black"),
        legend.text     = element_text(size = 14, color = "black", face = "plain"),
        legend.title    = element_text(size = 18, color = "black", face = "bold"),
        legend.background = element_blank())
p_dend

### Combine / export -------------------------------------------------------------
cluster_plot <- (p_bi | p_dend) + 
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 16))
cluster_plot

## MAP ----
map_cl_p <- ggplot() +
  geom_spatraster(data = map_cl) +
  scale_fill_manual(name = "Zones",
                    values = zone_cols, na.value = "transparent", na.translate = FALSE) +
  ggnewscale::new_scale("fill") +
  geom_sf(data = tms_sf_f, aes(fill = ward_zone), 
          shape = 21, color = "black", stroke = 1, size = 4) +
  scale_fill_manual(values = points_cols, name = 'Logger zone',
                    guide = guide_legend(theme = theme(
                      legend.position = "inside",
                      legend.position.inside = c(0.3, 0.8),
                      legend.direction = "horizontal"
                    ))) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3), 
                     labels = function(x) paste0(round(abs(x), 3), "°W")) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 4),
                     labels = function(y) paste0(round(abs(y), 2), "°S")) +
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
    legend.position.inside = c(0.22, 0.9),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.3), colour = NA),
    legend.margin     = margin(4, 8, 4, 8),
    legend.key = element_blank(),
    legend.spacing.x = unit(1, "cm"))

map_cl_p

map_cols <- c("Non-hot" = "#648FFF33", "Hot" = zone_cols[["Hot"]])
map_hot_p <- ggplot() +
  geom_spatraster(data = map_hot) +
  scale_fill_manual(name = "Zones",
                    values = map_cols, na.value = "transparent", na.translate = FALSE) +
  ggnewscale::new_scale("fill") +
  geom_sf(data = tms_sf_f, aes(fill = ward_zone), 
          shape = 21, color = "black", stroke = 1, size = 4) +
  scale_fill_manual(values = points_cols, name = 'Logger zone',
                    guide = guide_legend(theme = theme(
                      legend.position = "inside",
                      legend.position.inside = c(0.3, 0.8),
                      legend.direction = "horizontal"
                    ))) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3), 
                     labels = function(x) paste0(round(abs(x), 3), "°W")) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 4),
                     labels = function(y) paste0(round(abs(y), 2), "°S")) +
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
    legend.position.inside = c(0.22, 0.9),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.3), colour = NA),
    legend.margin     = margin(4, 8, 4, 8),
    legend.key = element_blank(),
    legend.spacing.x = unit(1, "cm"))

map_hot_p

## Zones table for each variable -----
zone_table <- final_table_cl |>
  left_join(logger_summary_composite_lst_f |>  filter(sensor_name %in% "TMS_T3") |> select(locality_id, logger_id, mat_fitted, lst_nearest),
            by = join_by(locality_id, logger_id)) |> 
  select(ward_zone, mat_air, tmax_avg, tmin_avg, mat_soil, mat_fitted, lst_nearest) |>
  pivot_longer(-ward_zone, names_to = "variable") |>
  mutate(variable_name = case_when(variable == "mat_air" ~ "air MAT",
                                   variable == "tmax_avg" ~ "Tmax",
                                   variable == "tmin_avg" ~ "Tmin",
                                   variable == "mat_soil" ~ "soil MAT",
                                   variable == "mat_fitted" ~ "fitted MAT",
                                   variable == "lst_nearest" ~ "LST"),
         variable_name = fct_relevel(variable_name, "Tmin", "Tmax", "air MAT", "fitted MAT", "soil MAT", "LST")) |>
  group_by(ward_zone, variable_name) |>
  summarise(txt = sprintf("%.1f (%.1f-%.1f)", mean(value), min(value), max(value)),
            .groups = "drop") |>
  pivot_wider(names_from = ward_zone, values_from = txt) |> 
  flextable() |> 
  autofit()

zone_table

# EXPORT #######################################################################
## Rasters -----
writeRaster(map_cl, "data/processed/three_zones_map.tif", overwrite = TRUE)
writeRaster(map_hot, "data/processed/two_zones_map.tif", overwrite = TRUE)

## Tables ----
save_as_docx(zone_table, path = "results/tables/tzone_table.docx")
write_rds(final_table_cl, "data/processed/tms/logger_zones.rds")

## Figures -----
### Cluster ----
ggsave("results/img/png/cluster_plot.png", cluster_plot,
       width = 14, height = 8, dpi = 300, bg = "white")
ggsave("results/img/pdf/cluster_plot.pdf", cluster_plot,
       width = 14, height = 8, dpi = 300, bg = "white")


### Map -----
e <- ext(mat_map_masked)
map_ratio <- (e$ymax - e$ymin) / (e$xmax - e$xmin)   # height / width

ggsave("results/img/png/map_hot_p.png", map_hot_p,
       width = 9, height = 9 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")

ggsave("results/img/pdf/map_hot_p.pdf", map_hot_p,
       width = 9, height = 9 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")


ggsave("results/img/png/map_cl_p.png", map_cl_p,
       width = 9, height = 9 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")

ggsave("results/img/pdf/map_cl_p.pdf", map_cl_p,
       width = 9, height = 9 * map_ratio + 0.6,   # + a bit for axis labels
       dpi = 300, bg = "white")

