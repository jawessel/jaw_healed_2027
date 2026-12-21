# This Rscript is used to process Satellite PM2.5 data to InMAP grids
# Primary author: Jinyu Shiwang
# AI Assistance Disclosure: This script was developed with assistance from OpenAI Codex for code drafting, debugging, and workflow refinement. 
# All scientific decisions, data-processing choices, and final code were reviewed and validated by the author(s), who take full responsibility for the resulting analyses and outputs.

library(terra)
library(data.table)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(scales)

base_dir <- getwd()
inmap_path <- "../../../intermediate_model_outputs/3_air_quality/global_InMAP/default_2021_run/inmap_output_2021CEDS.shp" ## To extract InMAP outputs' grids

nc_files <- sort(list.files(base_dir, pattern = "[.]nc$", full.names = TRUE))

temp_dir <- file.path(base_dir, ".terra_tmp_satellite_pm25")
cleanup_temp <- function() {
  try(gc(), silent = TRUE)
  try(terra::tmpFiles(remove = TRUE), silent = TRUE)
  if (dir.exists(temp_dir)) unlink(temp_dir, recursive = TRUE, force = TRUE)
}

run_pipeline <- function() {
terraOptions(tempdir = temp_dir, memfrac = 0.6, progress = 3)

extract_year <- function(path) {
  year <- regmatches(basename(path), regexpr("20[0-9]{2}", basename(path)))
}

atomic_fwrite <- function(x, path) {
  partial <- paste0(path, ".part")
  if (file.exists(partial)) file.remove(partial)
  fwrite(x, partial)
  if (file.exists(path)) file.remove(path)
}

atomic_ggsave <- function(plot, path, width = 12, height = 6.5, dpi = 600) {
  partial <- paste0(path, ".part.png")
  if (file.exists(partial)) file.remove(partial)
  ggsave(partial, plot = plot, width = width, height = height, dpi = dpi)
  if (file.exists(path)) file.remove(path)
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

pm_colors <- c("white", "#ffffb2", "#fed976", "#fd8d3c", "#f03b20","#dd1c77", "#9c27d3", "#3f00ff", "#000000")

cat("Reading the InMAP grid...\n")
inmap_sf <- st_read(inmap_path, quiet = TRUE)
if (is.na(st_crs(inmap_sf))) st_crs(inmap_sf) <- 4326
inmap_sf <- st_transform(inmap_sf, 4326)
inmap_sf$grid_id <- seq_len(nrow(inmap_sf))

inmap_vect <- vect(inmap_sf)


# All InMAP cells are rectangles. Save their bounds and centers so the CSV can be joined back to the shapefile or reconstructed without storing geometry.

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
  stop("Could not establish a one-to-one InMAP grid lookup")
}

template <- rast(nc_files[[1]])
if (nlyr(template) != 1L) stop("Expected one PM2.5 layer in each NetCDF file")

same_geometry <- vapply(nc_files, function(path) {
  compareGeom(template, rast(path), stopOnError = FALSE)
}, logical(1))
if (!all(same_geometry)) {
  stop("The five NetCDF files do not share an identical raster geometry")
}


# Rasterize the irregular InMAP grid once on the 0.01-degree satellite grid.
# Each satellite cell center receives exactly one InMAP grid ID. 
# The resulting zone raster is reused for all five annual rasters and removed on completion.

zone_path <- file.path(temp_dir, "InMAP_grid_id_0p01_TEMP.tif")
if (file.exists(zone_path)) file.remove(zone_path)

cat("Creating the reusable InMAP grid-ID template...\n")
zones <- rasterize(
  inmap_vect,
  template,
  field = "grid_id",
  touches = FALSE,
  filename = zone_path,
  overwrite = TRUE,
  wopt = list(
    datatype = "INT4S",
    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=6")
  )
)

world <- ne_countries(scale = "medium", returnclass = "sf") |>
  st_transform(4326)

summary_rows <- vector("list", length(nc_files))
annual_pm25 <- vector("list", length(nc_files))

for (i in seq_along(nc_files)) {
  input_file <- nc_files[[i]]
  year <- extract_year(input_file)
  stem <- tools::file_path_sans_ext(basename(input_file))
  output_csv <- file.path(base_dir, paste0(stem, "_InMAP_grid.csv"))
  output_png <- file.path(
    base_dir,
    paste0("Global_TotalPM25_Satellite_", year, "_InMAP_grid.png")
  )

  cat(sprintf("[%d/%d] Aggregating %s to the InMAP grid...\n",
              i, length(nc_files), basename(input_file)))

  pm25 <- rast(input_file)
  names(pm25) <- "PM25"

  # Convert the satellite fill values to NA before calculating grid means.
  pm25_clean <- ifel(pm25 <= -900, NA, pm25)
  grid_means <- as.data.table(zonal(pm25_clean, zones, fun = "mean", na.rm = TRUE))
  setnames(grid_means, c("grid_id", "PM25"))

  valid_cell_counts <- as.data.table(zonal(pm25_clean, zones, fun = "notNA"))
  setnames(valid_cell_counts, c("grid_id", "valid_satellite_cells"))
  valid_cell_counts[, valid_satellite_cells := as.integer(valid_satellite_cells)]

  grid_statistics <- merge(
    grid_means,
    valid_cell_counts,
    by = "grid_id",
    all = TRUE,
    sort = FALSE
  )

  result <- merge(
    grid_lookup,
    grid_statistics,
    by = "grid_id",
    all.x = TRUE,
    sort = FALSE
  )
  setorder(result, grid_id)
  result[is.na(valid_satellite_cells), valid_satellite_cells := 0L]
  result[valid_satellite_cells == 0L, PM25 := NA_real_]
  if (any((result$valid_satellite_cells > 0L) != !is.na(result$PM25))) {
    stop("PM25 and valid_satellite_cells are inconsistent for ", basename(input_file))
  }
  result[, year := as.integer(year)]

  csv_result <- copy(result)
  coordinate_columns <- c(
    "longitude", "latitude", "xmin", "xmax", "ymin", "ymax",
    "grid_width", "grid_height"
  )
  csv_result[, (coordinate_columns) := lapply(.SD, round, digits = 7),
             .SDcols = coordinate_columns]
  csv_result[, PM25 := round(PM25, 5)]
  setcolorder(
    csv_result,
    c("grid_id", "year", "valid_satellite_cells", "longitude", "latitude",
      "xmin", "xmax", "ymin", "ymax", "grid_width", "grid_height", "PM25")
  )
  atomic_fwrite(csv_result, output_csv)

  plot_sf <- inmap_sf
  plot_sf$TotalPM25 <- result$PM25

  p_sat_global <- ggplot() +
    geom_sf(data = plot_sf, aes(fill = TotalPM25), color = NA) +
    geom_sf(data = world, fill = NA, color = "black", linewidth = 0.18) +
    scale_fill_gradientn(
      colors = pm_colors,
      limits = c(0, 60),
      breaks = c(0, 0.001, 10, 20, 30, 40, 50, 60),
      oob = scales::squish,
      na.value = "white",
      name = expression("PM"[2.5]~"concentrations (\u00B5g/m\u00B3)"),
      labels = function(x) as.integer(round(x))
    ) +
    coord_sf(xlim = c(-180, 180), ylim = c(-90, 90), expand = FALSE) +
    scale_x_continuous(
      breaks = c(-120, -60, 0, 60, 120),
      labels = lon_label
    ) +
    scale_y_continuous(
      breaks = c(-60, -30, 0, 30, 60),
      labels = lat_label
    ) +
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
    labs(title = paste0("Satellite-derived PM2.5: ", year), x = "", y = "")

  atomic_ggsave(p_sat_global, output_png)

  # Build the five-year result from the values actually exported to annual CSVs.
  annual_pm25[[i]] <- csv_result[, .(grid_id, PM25, valid_satellite_cells)]

  summary_rows[[i]] <- data.table(
    year = as.integer(year),
    input_file = basename(input_file),
    csv_file = basename(output_csv),
    png_file = basename(output_png),
    inmap_grids = nrow(result),
    grids_with_data = sum(!is.na(result$PM25)),
    grids_with_zero_valid_satellite_cells = sum(result$valid_satellite_cells == 0L),
    valid_satellite_cells = sum(result$valid_satellite_cells),
    pm25_min = min(result$PM25, na.rm = TRUE),
    pm25_mean = mean(result$PM25, na.rm = TRUE),
    pm25_max = max(result$PM25, na.rm = TRUE),
    csv_bytes = file.info(output_csv)$size,
    png_bytes = file.info(output_png)$size
  )

  rm(
    pm25, pm25_clean, grid_means, valid_cell_counts, grid_statistics,
    result, csv_result, plot_sf, p_sat_global
  )
  gc()
}

cat("Calculating the 2019-2023 five-year mean on the InMAP grid...\n")
annual_long <- rbindlist(annual_pm25)
five_year_means <- annual_long[, .(
  years_with_data = sum(valid_satellite_cells > 0L),
  # Match the five-year PM25 time scale using the mean annual valid-cell count.
  valid_satellite_cells = mean(valid_satellite_cells),
  PM25 = if (all(valid_satellite_cells == 0L)) {
    NA_real_
  } else {
    mean(PM25, na.rm = TRUE)
  }
), by = grid_id]

five_year_result <- merge(
  grid_lookup,
  five_year_means,
  by = "grid_id",
  all.x = TRUE,
  sort = FALSE
)
setorder(five_year_result, grid_id)
if (any((five_year_result$valid_satellite_cells > 0L) !=
        !is.na(five_year_result$PM25))) {
  stop("Five-year PM25 and valid_satellite_cells are inconsistent")
}

five_year_csv <- copy(five_year_result)
coordinate_columns <- c(
  "longitude", "latitude", "xmin", "xmax", "ymin", "ymax",
  "grid_width", "grid_height"
)
five_year_csv[, (coordinate_columns) := lapply(.SD, round, digits = 7),
              .SDcols = coordinate_columns]
five_year_csv[, PM25 := round(PM25, 5)]
five_year_csv[, period := "2019-2023 average"]
setcolorder(
  five_year_csv,
  c("grid_id", "period", "years_with_data", "valid_satellite_cells",
    "longitude", "latitude", "xmin", "xmax", "ymin", "ymax",
    "grid_width", "grid_height", "PM25")
)

five_year_csv_path <- file.path(
  base_dir,
  "Satellite_PM25_2019-2023_5-year-average_InMAP_grid.csv"
)
atomic_fwrite(five_year_csv, five_year_csv_path)

five_year_plot_sf <- inmap_sf
five_year_plot_sf$TotalPM25 <- five_year_result$PM25

p_five_year <- ggplot() +
  geom_sf(data = five_year_plot_sf, aes(fill = TotalPM25), color = NA) +
  geom_sf(data = world, fill = NA, color = "black", linewidth = 0.18) +
  scale_fill_gradientn(
    colors = pm_colors,
    limits = c(0, 60),
    breaks = c(0, 0.001, 10, 20, 30, 40, 50, 60),
    oob = scales::squish,
    na.value = "white",
    name = expression("PM"[2.5]~"concentrations (\u00B5g/m\u00B3)"),
    labels = function(x) as.integer(round(x))
  ) +
  coord_sf(xlim = c(-180, 180), ylim = c(-90, 90), expand = FALSE) +
  scale_x_continuous(
    breaks = c(-120, -60, 0, 60, 120),
    labels = lon_label
  ) +
  scale_y_continuous(
    breaks = c(-60, -30, 0, 30, 60),
    labels = lat_label
  ) +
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
  labs(
    title = "Satellite-derived PM2.5: 2019-2023 average",
    x = "",
    y = ""
  )

five_year_png_path <- file.path(
  base_dir,
  "Global_TotalPM25_Satellite_2019-2023_5-year-average_InMAP_grid.png"
)
atomic_ggsave(p_five_year, five_year_png_path)

five_year_summary <- data.table(
  period = "2019-2023 average",
  inmap_grids = nrow(five_year_result),
  grids_with_data = sum(!is.na(five_year_result$PM25)),
  grids_with_all_five_years = sum(five_year_result$years_with_data == 5L),
  grids_with_zero_valid_satellite_cells = sum(
    five_year_result$valid_satellite_cells == 0L
  ),
  valid_satellite_cells = sum(five_year_result$valid_satellite_cells),
  pm25_min = min(five_year_result$PM25, na.rm = TRUE),
  pm25_mean = mean(five_year_result$PM25, na.rm = TRUE),
  pm25_max = max(five_year_result$PM25, na.rm = TRUE),
  csv_bytes = file.info(five_year_csv_path)$size,
  png_bytes = file.info(five_year_png_path)$size
)

summary_table <- rbindlist(summary_rows)
summary_path <- file.path(base_dir, "Satellite_PM25_InMAP_grid_processing_summary.csv")
atomic_fwrite(summary_table, summary_path)

if (file.exists(zone_path)) file.remove(zone_path)

print(summary_table)
print(five_year_summary)
cat("Completed. Summary: ", summary_path, "\n", sep = "")
}

tryCatch(run_pipeline(), finally = cleanup_temp())
