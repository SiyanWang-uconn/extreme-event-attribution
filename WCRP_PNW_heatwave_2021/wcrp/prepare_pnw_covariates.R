# Prepare annual and monthly covariates for the 2021 Pacific Northwest case.
# Run section by section in RStudio. The only extra package is ncdf4.

# Paths and settings -----------------------------------------------------------
project_dir <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
input_dir <- file.path(project_dir, "data/raw")
output_dir <- file.path(project_dir, "data/processed/pnw_covariates")
ghg_file <- file.path(input_dir, "igcc_2025/ERF_best_aggregates.csv")
enso_file <- file.path(input_dir, "enso/ersst5.nino.mth.91-20.ascii")
drought_file <- file.path(
  input_dir, "drought",
  "scPDSI.cru_ts4.09early1.1901.2024.cal_1901_24.bams.2025.GLOBAL.IGBP.WHC.1901.2024.nc"
)
station_file <- file.path(
  project_dir, "outputs/pnw_heatwave/ghcn_stations/seattle_princeton/selected_stations.csv"
)
years <- 1950:2021
longitude_bounds <- c(-123, -119)
latitude_bounds <- c(45, 52)
station_ids <- c(seattle = "USW00024233", princeton = "CAN01126510")
season_months <- list(mam = 3:5, jja = 6:8)

# Annual GHG forcing and monthly Niño 3.4 --------------------------------------
monthly <- data.frame(year = rep(years, each = 12), month = rep(1:12, length(years)))
make_month_date <- function(year, month) as.Date(sprintf("%04d-%02d-01", year, month))
monthly$date <- make_month_date(monthly$year, monthly$month)

ghg <- read.csv(ghg_file)
ghg <- ghg[ghg$timebound_lower %in% years, ]
stopifnot(nrow(ghg) == length(years), !anyDuplicated(ghg$timebound_lower))
annual_ghg <- ghg$wmghg[match(years, ghg$timebound_lower)]

enso_header <- strsplit(trimws(readLines(enso_file, n = 1L)), "[[:space:]]+")[[1L]]
anomaly_col <- match("NINO3.4", enso_header) + 1L
stopifnot(identical(enso_header[anomaly_col], "ANOM"))
enso <- read.table(enso_file, skip = 1L)
enso <- enso[enso[[1L]] %in% years, ]
enso_dates <- make_month_date(enso[[1L]], enso[[2L]])
stopifnot(nrow(enso) == nrow(monthly), !anyDuplicated(enso_dates))
monthly$nino34_anomaly_c <- enso[[anomaly_col]][match(monthly$date, enso_dates)]
stopifnot(all(is.finite(monthly$nino34_anomaly_c)), all(abs(monthly$nino34_anomaly_c) < 20))

# Drought on the regional grid and at the two stations -------------------------
stations <- read.csv(station_file)
stations <- stations[match(station_ids, stations$station_id), ]
stopifnot(identical(stations$station_id, unname(station_ids)))

# Read the contiguous study subgrid and months, then close the source file.
read_drought <- function(path, dates, lon_bounds, lat_bounds) {
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc))
  stopifnot(identical(
    vapply(nc$var$scpdsi$dim, function(d) d$name, character(1)),
    c("longitude", "latitude", "time")
  ))
  lon <- nc$dim$longitude$vals
  lat <- nc$dim$latitude$vals
  time <- nc$dim$time
  stopifnot(identical(time$units, "days since 1900-01-01 00:00:00"))
  source_dates <- as.Date(time$vals, origin = "1900-01-01")
  month_index <- match(dates, as.Date(format(source_dates, "%Y-%m-01")))
  lon_index <- which(lon >= lon_bounds[1L] & lon <= lon_bounds[2L])
  lat_index <- which(lat >= lat_bounds[1L] & lat <= lat_bounds[2L])
  stopifnot(length(lon_index) > 0, length(lat_index) > 0, !anyNA(month_index),
            all(diff(month_index) == 1L))
  values <- ncdf4::ncvar_get(
    nc, "scpdsi",
    start = c(min(lon_index), min(lat_index), min(month_index)),
    count = c(length(lon_index), length(lat_index), length(month_index)),
    collapse_degen = FALSE
  )
  list(values = values, longitude = lon[lon_index], latitude = lat[lat_index])
}

drought <- read_drought(drought_file, monthly$date, longitude_bounds, latitude_bounds)
grid <- expand.grid(longitude = drought$longitude, latitude = drought$latitude)
cell_month <- matrix(drought$values, nrow = nrow(grid), ncol = nrow(monthly))
valid_months <- rowSums(is.finite(cell_month))
complete_cells <- valid_months == nrow(monthly)
stopifnot(any(complete_cells))

# Fixed land mask and area weights. Lower scPDSI values indicate drier conditions.
area_weights <- cos(grid$latitude[complete_cells] * pi / 180)
monthly$scpdsi_pnw <- as.numeric(
  crossprod(area_weights / sum(area_weights), cell_month[complete_cells, , drop = FALSE])
)
station_lon_index <- vapply(stations$longitude, function(lon) {
  which.min(abs(lon - drought$longitude))
}, integer(1))
station_lat_index <- vapply(stations$latitude, function(lat) {
  which.min(abs(lat - drought$latitude))
}, integer(1))
monthly$scpdsi_seattle <- drought$values[station_lon_index[1L], station_lat_index[1L], ]
monthly$scpdsi_princeton <- drought$values[station_lon_index[2L], station_lat_index[2L], ]

drought_grid_summary <- c(
  total_cells = nrow(grid), complete_cells = sum(complete_cells),
  partial_cells = sum(valid_months > 0L & !complete_cells)
)
station_grid <- data.frame(
  station_id = stations$station_id, station = stations$name,
  station_longitude = stations$longitude, station_latitude = stations$latitude,
  grid_longitude = drought$longitude[station_lon_index],
  grid_latitude = drought$latitude[station_lat_index]
)

# Join by year and export the checked analysis inputs --------------------------
monthly$wmghg_w_m2 <- annual_ghg[match(monthly$year, years)]
monthly <- monthly[c(
  "date", "year", "month", "wmghg_w_m2", "nino34_anomaly_c",
  "scpdsi_pnw", "scpdsi_seattle", "scpdsi_princeton"
)]
season_vars <- c("nino34_anomaly_c", "scpdsi_pnw", "scpdsi_seattle", "scpdsi_princeton")
stopifnot(all(is.finite(as.matrix(monthly[c("wmghg_w_m2", season_vars)]))))
annual <- data.frame(year = years, wmghg_w_m2 = annual_ghg)

# JJA follows the seasonal comparison. MAM provides a pre-event spring window.
for (season in names(season_months)) {
  season_data <- monthly[monthly$month %in% season_months[[season]], ]
  stopifnot(all(table(season_data$year) == length(season_months[[season]])))
  season_avg <- aggregate(season_data[season_vars], list(year = season_data$year), mean)
  stopifnot(identical(season_avg$year, years))
  names(season_avg)[-1L] <- paste(season_vars, season, sep = "_")
  annual <- cbind(annual, season_avg[-1L])
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(monthly, file.path(output_dir, "pnw_covariates_monthly_1950_2021.csv"),
          row.names = FALSE)
write.csv(annual, file.path(output_dir, "pnw_covariates_annual_1950_2021.csv"),
          row.names = FALSE)
print(drought_grid_summary)
print(station_grid, row.names = FALSE)
print(annual[annual$year == 2021L, ], row.names = FALSE)
