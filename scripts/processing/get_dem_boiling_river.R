################################################################################
# Get Boiling River's DEM
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date: October 29, 2026
#
# Description
# Obtain DEM for the Boiling River area
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("tidyverse", "sf", "terra", "tidyterra", "ggspatial", "elevatr")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

# PROCESSING ###################################################################
## Study area grid (Landsat grid: UTM 18N, negative northings, 30 m) ----
field_ext  <- ext(528855, 531555, -974775, -972795)
field_grid <- rast(field_ext, resolution = 30, crs = "EPSG:32618")

## Download DEM only around the study area ----
aoi <- vect(field_ext, crs = "EPSG:32618") |> 
  st_as_sf() |> 
  st_buffer(500) |>                      # margin so edges interpolate cleanly
  st_transform(4326)

dem_raw <- get_elev_raster(locations = aoi, z = 12, clip = "bbox") |> rast()

## Project onto the study grid (reprojects + aligns cells with LST) ----
dem_field_site <- project(dem_raw, field_grid, method = "bilinear")

# ANALYSIS #####################################################################

# VISUALIZE ####################################################################
plot(dem_field_site, main = "Boiling River Micro-DEM")

ggplot() +
  geom_spatraster(data = dem_field_site) +
  scale_fill_terrain_c(name = "Elevation (m asl)", alpha = 1,
                       guide = guide_colorbar(
                         title.position = "top",
                         direction = "horizontal",
                         order = 1,
                         barwidth = unit(7, "cm"),
                         barheight = unit(0.4, "cm"))) +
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
                         pad_x = unit(1.2, "cm"), pad_y = unit(0.8, "cm"),
                         height = unit(1.8, "cm"), width = unit(1.8, "cm"),
                         which_north = "true",
                         style = north_arrow_fancy_orienteering(
                           text_size = 16))+
  theme_bw() + 
  theme(
    panel.grid      = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
    axis.text.x     = element_text(size = 16, color = "black"),
    axis.text.y     = element_text(size = 16, color = "black"),
    axis.title.y    = element_text(size = 20, hjust = 0.5, vjust = 0.5, color = "black"),
    axis.title.x    = element_text(size = 20, color = "black"),
    legend.text     = element_text(size = 14, color = "black",  face = "plain"),
    legend.title    = element_text(size = 18, color = "black", face = "bold"),
    legend.position = "bottom",
    legend.box      = "horizontal",
    legend.box.just = "top",
    legend.justification = "top"
  )

# EXPORT #######################################################################
writeRaster(dem_field_site, "data/processed/boiling_river_dem_z12.tif", overwrite = TRUE)
