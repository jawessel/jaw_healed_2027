# This Rscript is used to plot bias correction results for 2021
# AI Assistance Disclosure: This script was developed with assistance from OpenAI Codex for code drafting, debugging, and workflow refinement. 
# All scientific decisions, data-processing choices, and final code were reviewed and validated by the author(s), who take full responsibility for the resulting analyses and outputs.

library(dplyr)
library(sf)
library(terra)
library(data.table)
library(ggplot2)
library(rnaturalearth)
library(scales)
  
args <- commandArgs(trailingOnly = TRUE)

scenario<-'default_2021_run'
year<-2021

output_dir <- "../../../intermediate_model_outputs/3_air_quality/global_InMAP/default_2021_run"
inmap_shapefile <- file.path(output_dir, "inmap_output_2021CEDS.shp")

outdir <- "./output"
if (!dir.exists(outdir)) {dir.create(outdir, recursive = TRUE)}

satellite_dir <- "./satellite_data"
satellite_file <- file.path(satellite_dir, "Satellite_PM25_2019-2023_5-year-average_InMAP_grid.csv")
satellite_2021_file <- file.path(satellite_dir, "V6GL02.04.CNNPM25.GL.202101-202112_InMAP_grid.csv")

satellite_global_png_file <- file.path(outdir, "Satellite_2019-2023_5-year-average_Global_PM25.png")

inmap_csv_file <- file.path(outdir, paste0("InMAP_simulated_",scenario,"_",as.character(year),"_InMAP_grid.csv"))
inmap_global_png_file <- file.path(outdir, paste0("InMAP_",scenario,"_",as.character(year),"_Global_PM25.png"))

bias_csv_file <- file.path(outdir, paste0("Bias_",as.character(year),".csv"))
bias_png_file <- file.path(outdir, paste0("Bias_",as.character(year),".png"))

bias_distribution_png_file <- file.path(outdir, paste0("Satellite_vs_InMAP_",scenario,"_",as.character(year),"_PM25_distribution.png"))
bias_scatter_png_file <- file.path(outdir, paste0("Observed_vs_Simulated_",scenario,"_",as.character(year),"_PM25_scatter.png"))

atomic_fwrite <- function(x, path) {
  partial <- paste0(path, ".part")
  if (file.exists(partial)) file.remove(partial)
  fwrite(x, partial)
  if (file.exists(path)) file.remove(path)
  if (!file.rename(partial, path)) stop("Could not finalize CSV: ", path)
}
atomic_ggsave <- function(plot, path, width = 12, height = 6.5, dpi = 600) {
  partial <- paste0(path, ".part.png")
  if (file.exists(partial)) file.remove(partial)
  ggsave(
    partial,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  if (file.exists(path)) file.remove(path)
  if (!file.rename(partial, path)) stop("Could not finalize figure: ", path)
}
lon_label <- function(x) {
  vapply(x, function(v) {
    if (v < 0) paste0(abs(v), "\u00B0W")
    else if (v > 0) paste0(v, "\u00B0E")
    else "0\u00B0"
  }, character(1))
}
lat_label <- function(y) {
  vapply(y, function(v) {
    if (v < 0) paste0(abs(v), "\u00B0S")
    else if (v > 0) paste0(v, "\u00B0N")
    else "0\u00B0"
  }, character(1))
}

cat(paste0("Reading InMAP output for scenario: ",scenario," in year ",year,"...\n"))
inmap_sf <- st_read(inmap_shapefile, quiet = TRUE)
if (is.na(st_crs(inmap_sf))) st_crs(inmap_sf) <- 4326
inmap_sf <- st_transform(inmap_sf, 4326)
inmap_sf$grid_id <- seq_len(nrow(inmap_sf))

# ### total pm2.5
# inmap_sf$PM25 <- inmap_sf$BasePM25 + inmap_sf$TotalPM25
# inmap_sf <- rename(inmap_sf, "MarginPM25" = "TotalPM25")
# inmap_sf <- rename(inmap_sf, "TotalPM25" = "PM25")

# Reproduce exactly the grid metadata columns used by the satellite CSV files.
inmap_vect <- vect(inmap_sf)
grid_vertices <- as.data.table(geom(inmap_vect))
grid_lookup <- grid_vertices[, .(
  xmin = min(x),
  xmax = max(x),
  ymin = min(y),
  ymax = max(y)
), by = .(grid_id = geom)]
grid_lookup[, grid_id := as.integer(grid_id)]
setorder(grid_lookup, grid_id)
grid_lookup[, `:=`(
  longitude = (xmin + xmax) / 2,
  latitude = (ymin + ymax) / 2,
  grid_width = xmax - xmin,
  grid_height = ymax - ymin
)]

if (nrow(grid_lookup) != nrow(inmap_sf) ||
    !identical(grid_lookup$grid_id, seq_len(nrow(inmap_sf)))) {
  stop("Could not establish a one-to-one InMAP grid lookup")}

inmap_values <- as.numeric(inmap_sf$TotalPM25) # XX
inmap_table <- copy(grid_lookup)
inmap_table[, `:=`(year = 2021L, PM25 = inmap_values)] # XX

coordinate_columns <- c("longitude", "latitude", "xmin", "xmax", "ymin", "ymax","grid_width", "grid_height")
inmap_csv <- copy(inmap_table)
inmap_csv[, (coordinate_columns) := lapply(.SD, round, digits = 7), .SDcols = coordinate_columns]
inmap_csv[, PM25 := round(PM25, 5)]
setcolorder(inmap_csv, c("grid_id", "year", "longitude", "latitude", "xmin", "xmax", "ymin", "ymax", "grid_width", "grid_height", "PM25"))

cat("Writing InMAP output csv...\n")
atomic_fwrite(inmap_csv, inmap_csv_file)

cat("Reading satellite 2019-2023 mean...\n")
satellite <- fread(satellite_file)

required_satellite_columns <- c("grid_id","period","years_with_data","longitude","latitude","xmin","xmax","ymin","ymax","grid_width","grid_height","PM25")
missing_columns <- setdiff(required_satellite_columns, names(satellite))

if (length(missing_columns)) {stop("Satellite CSV is missing columns: ", paste(missing_columns, collapse = ", "))}
if (nrow(satellite) != nrow(inmap_table) || anyDuplicated(satellite$grid_id)) {stop("Satellite and InMAP grid tables are not one-to-one")}
setorder(satellite, grid_id)
if (!identical(as.integer(satellite$grid_id), inmap_table$grid_id)) {stop("Satellite and InMAP grid IDs do not match")}

max_coordinate_difference <- max(abs(as.matrix(satellite[, ..coordinate_columns]) - as.matrix(inmap_csv[, ..coordinate_columns])), na.rm = TRUE)
if (!is.finite(max_coordinate_difference) || max_coordinate_difference > 1e-6) {stop("Satellite and InMAP grid geometries do not match")}

bias_table <- copy(grid_lookup)
bias_table[, `:=`(
  year = 2021L,
  satellite_period = satellite$period,
  years_with_data = satellite$years_with_data,
  InMAP_PM25 = inmap_values,
  Satellite_PM25 = satellite$PM25,
  Bias = satellite$PM25 - inmap_values
)]

bias_csv <- copy(bias_table)
bias_csv[, (coordinate_columns) := lapply(.SD, round, digits = 7),
         .SDcols = coordinate_columns]
bias_csv[, `:=`(
  InMAP_PM25 = round(InMAP_PM25, 5),
  Satellite_PM25 = round(Satellite_PM25, 5),
  Bias = round(Bias, 5)
)]
setcolorder(bias_csv,c("grid_id","year","satellite_period","years_with_data","longitude","latitude","xmin","xmax",
                       "ymin","ymax","grid_width","grid_height","InMAP_PM25","Satellite_PM25","Bias"))
atomic_fwrite(bias_csv, bias_csv_file)

finite_bias <- bias_table$Bias[is.finite(bias_table$Bias)]
if (!length(finite_bias)) {stop("No finite bias values were calculated")}

# Use a robust symmetric scale for the map while retaining all values in CSV.
central_limits <- quantile(finite_bias, probs = c(0.05, 0.95), na.rm = TRUE)
bias_limit <- ceiling(max(abs(central_limits)) / 10) * 10
bias_breaks <- seq(-bias_limit, bias_limit, length.out = 5)

plot_sf <- inmap_sf
plot_sf$Bias <- bias_table$Bias
world <- ne_countries(scale = "medium", returnclass = "sf") |>
  st_transform(4326)

pm_colors <- c("white", "#ffffb2", "#fed976", "#fd8d3c", "#f03b20", "#dd1c77", "#9c27d3", "#3f00ff", "#000000")

# pm_colors <- c("white", "#ffffb2", "#ffea94", "#fed976", "#ffb359", "#fd8d3c", "#f7642e", "#f03b20", "#e62b4c", 
#                         "#dd1c77", "#bd21a5", "#9c27d3", "#6d17e9", "#3f00ff", "#2a00aa", "#150055", "#000000")

make_pm25_map <- function(map_sf, title) {
  my_breaks <- c(0, 0.001, 1, 2, 5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90)
  my_limits <- c(0,90)
  ggplot() +
    geom_sf(data = map_sf, aes(fill = TotalPM25), color = NA) +
    geom_sf(data = world, fill = NA, color = "black", linewidth = 0.18) +
    scale_fill_gradientn(
      colors = pm_colors,
      limits = my_limits,
      #values = scales::rescale(my_breaks, to = c(0, 1), from = my_limits),
      breaks = c(0, 0.001, 15, 30, 45, 60, 75, 90), #breaks = my_breaks,
      oob = scales::squish,
      na.value = "white",
      name = expression("PM"[2.5]~"concentrations ("*mu*"g/m"^3*")"),
      labels = function(x) as.integer(round(x))
    ) +
    coord_sf(xlim = c(-180, 180), ylim = c(-90, 90), expand = FALSE) +
    scale_x_continuous(breaks = c(-120, -60, 0, 60, 120), labels = lon_label) +
    scale_y_continuous(breaks = c(-60, -30, 0, 30, 60), labels = lat_label) +
    theme_classic() +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.4),
      axis.ticks = element_line(color = "black", linewidth = 0.4),
      axis.title = element_text(size = 15, face = "bold"),
      axis.text = element_text(size = 14, color = "black"),
      legend.position = "bottom",
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12),
      legend.key.width = grid::unit(2, "cm"),
      legend.key.height = grid::unit(0.35, "cm"),
      plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
    ) +
    labs(title = title, x = "", y = "")
}


inmap_plot_sf <- inmap_sf
inmap_plot_sf$TotalPM25 <- inmap_values # XX
p_inmap_global <- make_pm25_map(inmap_plot_sf, paste0("InMAP PM2.5 concentrations: ",scenario," (",year,")"))
atomic_ggsave(p_inmap_global, inmap_global_png_file)


satellite_plot_sf <- inmap_sf
satellite_plot_sf$TotalPM25 <- satellite$PM25 # XX
p_satellite_global <- make_pm25_map(satellite_plot_sf, "Satellite PM2.5 concentrations (2019-2023 mean)")
atomic_ggsave(p_satellite_global, satellite_global_png_file)

p_bias <- ggplot() +
  geom_sf(data = plot_sf, aes(fill = Bias), color = NA) +
  geom_sf(data = world, fill = NA, color = "black", linewidth = 0.18) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-bias_limit, bias_limit),
    breaks = bias_breaks,
    oob = scales::squish,
    na.value = "white",
    name = expression(Delta*"PM"[2.5]~"("*mu*"g/m"^3*")"),
    labels = function(x) as.integer(round(x))
  ) +
  coord_sf(xlim = c(-180, 180), ylim = c(-90, 90), expand = FALSE) +
  scale_x_continuous(breaks = c(-120, -60, 0, 60, 120),labels = lon_label) +
  scale_y_continuous(breaks = c(-60, -30, 0, 30, 60),labels = lat_label) +
  theme_classic() +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.4),
    axis.title = element_text(size = 15, face = "bold"),
    axis.text = element_text(size = 14, color = "black"),
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    legend.key.width = grid::unit(1.5, "cm"),
    legend.key.height = grid::unit(0.35, "cm"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
  ) +
  labs(title = paste0("PM2.5 bias: Satellite (2019-2023 mean) - InMAP (",as.character(year),")"),x = "",y = "")

atomic_ggsave(p_bias, bias_png_file)

cat("InMAP global PM2.5 PNG: ", inmap_global_png_file, "\n", sep = "")
cat("Satellite global PM2.5 PNG: ", satellite_global_png_file, "\n", sep = "")


paired_distribution <- bias_table[is.finite(InMAP_PM25) & is.finite(Satellite_PM25)]
if (!nrow(paired_distribution)) {stop("No paired finite PM25 values are available for the distribution plot")}

distribution_levels <- c(paste0("InMAP (",as.character(year),")"), "Satellite (2019-2023 mean)")
distribution_data <- rbindlist(list(data.table(
    Source = distribution_levels[[1]],
    PM25 = paired_distribution$InMAP_PM25),
  data.table(
    Source = distribution_levels[[2]],
    PM25 = paired_distribution$Satellite_PM25)
))
distribution_data[, Source := factor(Source, levels = distribution_levels)]

distribution_stats <- distribution_data[, .(
  mean_PM25 = mean(PM25),
  median_PM25 = median(PM25)
), by = Source]
distribution_xmax <- ceiling(
  quantile(distribution_data$PM25, 0.99, na.rm = TRUE) / 10
) * 10
distribution_colors <- c(
  "InMAP (2021)" = "#2166AC",
  "Satellite (2019-2023 mean)" = "#B2182B"
)

p_distribution <- ggplot(
  distribution_data,
  aes(x = PM25, color = Source, fill = Source)
) +
  geom_density(alpha = 0.16, linewidth = 1.15, adjust = 1.1) +
  geom_vline(
    data = distribution_stats,
    aes(xintercept = median_PM25, color = Source),
    linetype = "dashed",
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  scale_color_manual(values = distribution_colors) +
  scale_fill_manual(values = distribution_colors) +
  coord_cartesian(xlim = c(0, distribution_xmax), expand = FALSE) +
  scale_x_continuous(
    breaks = seq(0, distribution_xmax, by = 10),
    expand = expansion(mult = c(0, 0.01))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  guides(
    color = guide_legend(title = NULL, override.aes = list(linewidth = 1.2)),
    fill = "none"
  ) +
  theme_classic() +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.4),
    axis.title = element_text(size = 15, face = "bold"),
    axis.text = element_text(size = 13, color = "black"),
    legend.position = "top",
    legend.text = element_text(size = 13),
    plot.title = element_text(size = 19, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, hjust = 0.5),
    plot.caption = element_text(size = 10, color = "grey30", hjust = 0)
  ) +
  labs(
    title = "Distribution of PM2.5 across paired InMAP grid cells (N=170,542)",
    x = expression("PM"[2.5]~"concentration ("*mu*"g/m"^3*")"),
    y = "Density",
    caption = paste0(
      "Each paired InMAP grid cell is weighted equally; dashed lines show medians.\n",
      "The x-axis is displayed through the joint 99th percentile; density uses all paired grids."
    )
  )

atomic_ggsave(
  p_distribution,
  bias_distribution_png_file,
  width = 10,
  height = 6.5,
  dpi = 600
)


scatter_data <- paired_distribution[, .(
  Observed = Satellite_PM25,
  Simulated = InMAP_PM25
)]
scatter_r <- cor(scatter_data$Observed, scatter_data$Simulated)
scatter_nmb <- sum(scatter_data$Simulated - scatter_data$Observed) /
  sum(scatter_data$Observed)
scatter_nme <- sum(abs(scatter_data$Simulated - scatter_data$Observed)) /
  sum(scatter_data$Observed)
scatter_limit <- 100
scatter_outside_display <- sum(
  scatter_data$Observed > scatter_limit |
    scatter_data$Simulated > scatter_limit
)

scatter_data[, Legend := factor("Paired grids", levels = "Paired grids")]
scatter_legend_label <- sprintf(
  "Paired grids (n = %s)\nR = %.3f\nNMB = %.1f\nNME = %.1f",
  format(nrow(scatter_data), big.mark = ","),
  scatter_r,
  scatter_nmb,
  scatter_nme
)

p_scatter <- ggplot(
  scatter_data,
  aes(x = Observed, y = Simulated)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    color = "black",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  geom_point(
    aes(color = Legend),
    size = 0.50,
    alpha = 0.2,
    stroke = 0
  ) +
  scale_color_manual(
    values = c("Paired grids" = "#2166AC"),
    labels = c("Paired grids" = scatter_legend_label),
    name = NULL,
    guide = guide_legend(
      override.aes = list(alpha = 0.8, size = 2.2)
    )
  ) +
  coord_equal(
    xlim = c(0, scatter_limit),
    ylim = c(0, scatter_limit),
    expand = FALSE
  ) +
  scale_x_continuous(
    breaks = seq(0, scatter_limit, by = 20),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    breaks = seq(0, scatter_limit, by = 20),
    expand = expansion(mult = 0)
  ) +
  theme_classic() +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.4),
    axis.title = element_text(size = 15, face = "bold"),
    axis.text = element_text(size = 13, color = "black"),
    legend.position = c(0.04, 0.96),
    legend.justification = c(0, 1),
    legend.text = element_text(size = 12, lineheight = 1.05),
    legend.background = element_rect(
      fill = scales::alpha("white", 0.92),
      color = "grey55",
      linewidth = 0.3
    ),
    legend.margin = margin(6, 8, 6, 8),
    plot.title = element_text(size = 19, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12.5, hjust = 0.5),
    plot.caption = element_text(size = 9.5, color = "grey30", hjust = 0)
  ) +
  labs(
    title = "Observed vs Simulated PM2.5",
    x = expression("Observed PM"[2.5]~"(Satellite 2019-2023 mean, "*mu*"g/m"^3*")"),
    y = expression("Simulated PM"[2.5]~"(InMAP 2021, "*mu*"g/m"^3*")"),
    caption = sprintf(
      paste0(
        "Axes display 0-100 µg/m³; %s grids (%.2f%%) outside this range are not shown.\n"
      ),
      format(scatter_outside_display, big.mark = ","),
      100 * scatter_outside_display / nrow(scatter_data)
    )
  )

p_scatter

atomic_ggsave(
  p_scatter,
  bias_scatter_png_file,
  width = 8,
  height = 9.2,
  dpi = 600
)

cat("Scatter diagnostic PNG: ", bias_scatter_png_file, "\n", sep = "")
cat(
  "Scatter metrics: R=", round(scatter_r, 2),
  ", NMB=", round(scatter_nmb, 2),
  ", NME=", round(scatter_nme, 2),
  sep = ""
)
