# Maps_final_25_2_26.R
# Supplementary mapping script for paper: load model results, create spatial maps,
# and export coefficient plots.

# Load required packages ----------------------------------------------------
library(RColorBrewer)
library(sf)
library(ggplot2)
library(reshape2)
library(patchwork)

data_dir <- "data"
load(file.path(data_dir, "Hotel_complete_mgwrsar.RData"))
model_sf <- st_as_sf(final, coords = c("longitude", "latitude"), crs = 4326)

# Load administrative boundaries --------------------------------------------
shape_dir <- file.path(data_dir, "shape_files")
shp_path <- file.path(shape_dir, "IND_adm3.shp")
india_adm3 <- st_read(shp_path, quiet = TRUE)

bbox_custom <- st_bbox(c(
  xmin = 76.6,
  xmax = 78.0,
  ymin = 28.0,
  ymax = 28.9
), crs = st_crs(india_adm3))

bbox_polygon <- st_as_sfc(bbox_custom)

mgwrsar <- cbind(
  as.data.frame(mgwrsar_1_0_kv@coords),
  as.data.frame(mgwrsar_1_0_kv@Betav)
)
mgwrsar <- st_as_sf(mgwrsar, coords = c("x", "y"), crs = 4326)

# Crop the background map to the study area ---------------------------------
ncr_map <- st_crop(india_adm3, bbox_polygon)

my_colors <- c(
  "#08306B",
  "#2171B5",
  "#FC9272",
  "#CB181D"
)

sig_colors <- c(
  "FALSE" = "grey80",
  "TRUE" = "darkred"
)

var_to_plot <- c(
  "Distance_to_Tourist_Attraction",
  "Built_Area",
  "Nightlight_Intensity",
  "NDVI"
)

plot_list <- list()

for (coef_var in var_to_plot) {
  mgwrsar_plot <- mgwrsar
  coef_values <- mgwrsar_plot[[coef_var]]

  breaks <- unique(
    round(
      quantile(coef_values, probs = seq(0, 1, length.out = 5), na.rm = TRUE),
      3
    )
  )

  labels_4 <- c("min - Q1", "Q1 - Q2", "Q2 - Q3", "Q3 - max")

  mgwrsar_plot$coef_quantile <- cut(
    coef_values,
    breaks = breaks,
    include.lowest = TRUE,
    labels = labels_4
  )

  if (exists("t_values")) {
    mgwrsar_plot$significant <- abs(t_values[[coef_var]]) > 1.96
  } else {
    mgwrsar_plot$significant <- TRUE
  }

  mgwrsar_coef_plot <- mgwrsar_plot[!is.na(mgwrsar_plot$coef_quantile), ]
  mgwrsar_sig_plot <- mgwrsar_plot[!is.na(mgwrsar_plot$significant), ]

  p_coef <- ggplot() +
    geom_sf(data = ncr_map, fill = "grey95", color = "grey60", size = 0.3) +
    geom_sf(data = mgwrsar_coef_plot, aes(color = coef_quantile), size = 2) +
    scale_color_manual(values = my_colors, name = "Coefficient Level") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
    ggtitle(paste0("Coefficient: ", gsub("_", " ", coef_var)))

  p_sig <- ggplot() +
    geom_sf(data = ncr_map, fill = "grey95", color = "grey60", size = 0.3) +
    geom_sf(data = mgwrsar_sig_plot, aes(color = significant), size = 2) +
    scale_color_manual(values = sig_colors, name = "Significance") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
    ggtitle("Significance")

  title_plot <- ggplot() +
    annotate(
      "text",
      x = 0.5,
      y = 0.5,
      label = gsub("_", " ", coef_var),
      angle = 90,
      size = 6,
      fontface = "bold"
    ) +
    theme_void()

  combined_plot <-
    wrap_elements(title_plot) +
    wrap_elements(p_coef) +
    wrap_elements(p_sig) +
    plot_layout(
      ncol = 3,
      widths = c(0.06, 1, 1)
    )

  plot_list[[coef_var]] <- combined_plot
}

# Save the output plots -----------------------------------------------------
output_path <- file.path("output", "plots")
if (!dir.exists(output_path)) {
  dir.create(output_path, recursive = TRUE)
}

for (var in names(plot_list)) {
  ggsave(
    filename = paste0(output_path, var, "_paired.png"),
    plot = plot_list[[var]],
    width = 18,
    height = 8,
    dpi = 800
  )
}

