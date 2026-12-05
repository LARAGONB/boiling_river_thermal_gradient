################################################################################
# Title:
#
# Lina Marcela Aragón Baquero
# linamaragonb@gmail.com
# Date:
#
# Description: 
#
################################################################################
#
# SET UP #######################################################################

## Load packages ----------------------------------------------------------------
pkgs <- c("ggplot2", "cowplot", "ggspatial",
          "rnaturalearth", "sf", "terra", "tidyterra", "mapview",
          "ggmap", "giscoR", "ggnewscale", "maptiles",
          "magick")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data --------------------------------------------------------------------
### Countries in South America
sa_countries <- ne_countries(continent = "South America", scale = "medium", returnclass = "sf")

### TMS data
tms_sf <- read_sf("data/processed/tms_sf.gpkg")

### River
waterways <- st_read("data/raw/hotosm_per_waterways_lines_shp/hotosm_per_waterways_lines_shp.shp") 

### Photo
img  <- image_read("data/raw/IMG_3501.jpg") |> image_orient()

## Load functions ---------------------------------------------------------------


# PROCESSING ###################################################################
## Project the countries
sa_countries_utm <- sa_countries |> 
  st_transform(crs("EPSG:32618"))

## ESRI Imagery --------------
### Study area grid (Landsat grid: UTM 18N, negative northings, 30 m) ----
field_ext  <- ext(528855, 531555, -974775, -972795)
br_box <- as.polygons(field_ext, crs = "EPSG:32618")


### Download Esri World Imagery (satellite) tiles
esri_img <- get_tiles(
  br_box,
  provider = "Esri.WorldImagery",
  zoom = 16,        
  crop = TRUE,
  project = FALSE   
)

### Reproject to BR CRS
esri_utm <- project(esri_img, "EPSG:32618")

## Extract Boiling river -------------
boiling_river <- waterways |> 
  filter(grepl("shanay|timpishka|boiling", name, ignore.case = TRUE))


### Crop the river to match the temps_maps extension
boiling_river_crop <- boiling_river |> 
  st_transform(crs("EPSG:32618")) |> 
  vect() |> 
  crop(esri_utm) |> 
  st_as_sf()

boiling_river_crop_clean <- boiling_river_crop[1,]

# mean location of your points
mean_point <- tms_sf |> 
  st_union() |> 
  st_centroid()

mean_ll <- mean_point |>
  st_transform(4326) |>
  st_coordinates()

# ANALYSIS #####################################################################

# VISUALIZE ####################################################################
## Layout numbers ----
fig_w     <- 12
box_w_in  <- 2.64     
box_h_in  <- 3.05    
gap_in    <- 0.10     

fig_h  <- 2 * box_h_in + gap_in      
left_w <- box_w_in / fig_w         
box_h  <- box_h_in / fig_h         

box_asp <- (left_w * fig_w) / (box_h * fig_h)  

frame <- draw_line(x = c(0, 1, 1, 0, 0), y = c(0, 0, 1, 1, 0),
                   color = "black", linewidth = 0.8)

## River photo ----
info <- image_info(img)
if (info$width / info$height < box_asp) {
  img <- image_crop(img, geometry_area(info$width, round(info$width / box_asp)),
                    gravity = "center")
} else {
  img <- image_crop(img, geometry_area(round(info$height * box_asp), info$height),
                    gravity = "center")
}
river_photo <- ggdraw() + draw_image(img) + frame

## Overview map -----
overview_map <- ggplot() +
  geom_sf(data = sa_countries_utm,
          aes(fill = admin == "Peru"),
          color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c(`TRUE` = "grey75", `FALSE` = "grey90"), guide = "none") +
  geom_sf(data = mean_point, shape = 18, size = 8, color = "red", stroke = 1.2) +
  coord_sf(xlim = c(-83, -66), ylim = c(-24, 4),
           default_crs = sf::st_crs(4326), datum = NA,
           expand = FALSE, clip = "on") +
  annotate("text",
           x = mean_ll[,1],
           y = mean_ll[,2] - 1.5,
           label = "Peru", fontface = "bold", size = 5, color = "black") +
  theme_void() +
  theme(panel.background = element_rect(fill = "lightblue", color = NA),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
        plot.margin = margin(2, 2, 2, 2, "pt"))

overview_map

# Overview: extent matched to the box shape, no own border or margin
ylim_ov <- c(-21, 3)
xmid    <- -75
xhalf   <- diff(ylim_ov) * box_asp / 2
overview_map <- overview_map +
  coord_sf(xlim = c(xmid - xhalf, xmid + xhalf), ylim = ylim_ov,
           default_crs = sf::st_crs(4326), datum = NA,
           expand = FALSE, clip = "on") +
  theme(panel.border = element_blank(),
        plot.margin = margin(0, 0, 0, 0))
overview_framed <- ggdraw(overview_map) + frame


## BOILING RIVER MAP ----
br_map <- ggplot() +
  geom_spatraster_rgb(data = esri_utm) +
  geom_sf(data = boiling_river_crop_clean,
          aes(color = "Boiling River"), linewidth = 2, show.legend = "line") +
  geom_sf(data = tms_sf,
          aes(color = "TOMST logger", fill = "TOMST logger"),
          shape = 21, stroke = 1, size = 5, show.legend = "point") +
  geom_text_repel(
    data = tms_sf,
    aes(label = str_remove(logger_id, "TMS_"), geometry = geom),
    stat = "sf_coordinates",
    size = 5, fontface = "bold",
    min.segment.length = 0,     
    box.padding = 0.5,
    max.overlaps = Inf,
    bg.colour = "white", bg.r = 0.15) +
  scale_color_manual(
    name = NULL,
    values = c("Boiling River" = "darkblue", "TOMST logger" = "black"),
    guide = guide_legend(
      order = 1,
      keywidth = unit(1, "cm"),
      label.theme = element_text(size = 14, color = "black", face = "bold"),
      override.aes = list(
        linetype = c(1, 0),         
        shape    = c(NA, 21),        
        linewidth = c(2, 0),
        size     = c(NA, 4),
        fill     = c(NA, "#E1BE6A"),
        stroke   = c(NA, 1)))) +
  scale_fill_manual(values = c("TOMST logger" = "#E1BE6A"), guide = "none") +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3), 
                     labels = function(x) paste0(round(abs(x), 3), "°W")) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 4),
                     labels = function(y) paste0(round(abs(y), 2), "°S")) +
  coord_sf(expand = FALSE) +
  annotation_scale(location = "br",
                   pad_x = unit(0.2, "cm"), pad_y = unit(0.3, "cm"),
                   height = unit(0.45, "cm"),
                   text_cex = 1.3,
                   text_col = "white",
                   line_width = 1.5) +
  annotation_north_arrow(location = "br",
                         pad_x = unit(1.4, "cm"), pad_y = unit(0.8, "cm"),
                         height = unit(1.8, "cm"), width = unit(1.8, "cm"),
                         which_north = "true",
                         style = north_arrow_fancy_orienteering(
                           text_size = 16,
                           text_col = "white"))+
  labs(x = NULL, y = NULL) +
  theme_bw() + 
  theme(
    panel.grid      = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
    axis.text.x     = element_text(size = 16, color = "black"),
    axis.text.y     = element_text(size = 16, color = "black"),
    axis.title.y    = element_text(size = 18, hjust = 0.5, vjust = 0.5, color = "black"),
    axis.title.x    = element_text(size = 18, color = "black"),
    legend.text     = element_text(size = 14, color = "black", face = "plain"),
    legend.title    = element_text(size = 18, color = "black", face = "bold"),
    legend.position = "inside",
    legend.position.inside = c(0.25, 0.95),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.5), colour = NA),
    legend.margin     = margin(4, 8, 4, 8),
    legend.key = element_blank(),
    legend.spacing.x = unit(1, "cm"))

br_map

br_map <- br_map + theme(plot.margin = margin(4, 6, 2, 2, "pt"))

## Assemble ----
final_fig <- ggdraw() +
  draw_plot(overview_framed, x = 0, y = 1 - box_h, width = left_w, height = box_h) +
  draw_plot(river_photo,     x = 0, y = 0,         width = left_w, height = box_h) +
  draw_plot(br_map,          x = left_w + 0.005, y = 0,
            width = 1 - left_w - 0.005, height = 1) +
  draw_plot_label(label = c("(a)", "(b)", "(c)"),
                  x = c(0.005, 0.005, left_w + 0.01),
                  y = c(0.995, box_h - 0.005, 0.995),
                  hjust = 0, vjust = 1,       
                  size = 18, fontface = "bold")
# EXPORT #######################################################################
## Map

ggsave("results/img/png/fig1_study_site.png", final_fig,
       width = fig_w, height = fig_h, dpi = 300, bg = "white")

ggsave("results/img/pdf/fig1_study_site.pdf", final_fig,
       width = fig_w, height = fig_h, bg = "white")
