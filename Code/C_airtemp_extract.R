##########################################################################################
#### Preamble ####
##########################################################################################
#https://cds.climate.copernicus.eu/
#present HadISST2.2.0.0 1/4 degree SST and sea-ice forcing dataset
#future projections @ SSP585 forcing
library(terra)
library(ncdf4)
library(foreach)
library(dplyr)
library(lubridate)

arrival_dates <- readRDS("Data/Behaviour/BreedingSeasonStartEndDates.rds") |>
  subset(select = c(Species, Colony, ArrMean, DepMean)) |>
  setNames(c(
    "species",
    "colony",
    "arrival_julian_mean",
    "departure_julian_mean"
  )) |>
  dplyr::mutate(species = dplyr::if_else(species %in% "Fratercula_arctica", "AtPu", "BlKi")) |> #rename species and colony for consistency
  dplyr::mutate(
    colony = dplyr::case_when(
      colony == "Hjelmsøya" ~ "Hjelmsoya",
      colony == "Hornøya" ~ "Hornoya",
      colony == "Røst" ~ "Rost",
      colony == "Runde and Ålesund" ~ "Runde",
      colony == "Bjørnøya" ~ "Bjornoya",
      TRUE ~ colony
    )
  )  |> #clean colony names to be consistent across dataframes
  dplyr::mutate(
    arrival_date_mean = as.Date(arrival_julian_mean, origin = "2024-12-31"),
    #assume mean day is for a non-leapyear (2025 isn't a leap year) and that Jan 1st is day 1 (2024-12-31 is day 0)
    arrival_month_mean = lubridate::month(arrival_date_mean),
    arrival_day_mean = lubridate::day(arrival_date_mean),
    departure_date_mean = as.Date(departure_julian_mean, origin = "2024-12-31"),
    departure_month_mean = lubridate::month(departure_date_mean),
    departure_day_mean = lubridate::day(departure_date_mean)
  )

colony_locs <- rbind(
  readRDS("Data/Behaviour/puffin_position_data.RDS") |>
    dplyr::select(species, colony, col_lon, col_lat),
  readRDS("Data/Behaviour/kittiwake_position_data.RDS") |>
    dplyr::select(species, colony, col_lon, col_lat)
) |> #load bird location data which also contains colony coordinates
  dplyr::distinct() |> #drop duplicated rows
  dplyr::mutate(species = dplyr::if_else(species == "Atlantic puffin", "AtPu", "BlKi")) |>
  dplyr::mutate(
    colony = dplyr::case_when(
      colony == "Hjelmsøya" ~ "Hjelmsoya",
      colony == "Hornøya" ~ "Hornoya",
      colony == "Røst" ~ "Rost",
      colony == "Runde and Ålesund" ~ "Runde and Alesund",
      colony == "Bjørnøya" ~ "Bjornoya",
      TRUE ~ colony
    )
  )  |> #clean colony names to be consistent across dataframes
  dplyr::rename(lon = col_lon, lat = col_lat) |>
  dplyr::mutate(ID = 1:dplyr::n()) |>
  dplyr::left_join(arrival_dates, by = c("species", "colony"))

##########################################################################################
#### Load daily surface temperature (@2m) and rotate ####
##########################################################################################

raw_airtemp_files <- fs::dir_ls(
  path = c(
    "Data/TAS/raw/highresSST-present-daily",
    "Data/TAS/raw/highresSST-future-daily"
  ),
  glob = "*.nc",
  recurse = TRUE
) #list all data files with `target_year` suffix

#Need to rotate the CMIP6 rasters in to -180:180 longitude rather than 0:360 longitude.
#Due to the number of dates, this stage is very slow. Therefore we parallelise and save
#the rotated files for use downstream
cl <- parallel::makeCluster(2)
doParallel::registerDoParallel(cl)

foreach::foreach(f = seq_along(raw_airtemp_files),
                 .packages = c("terra")) %dopar%
  {
    new_file <- gsub("\\.nc$", "_rotated.nc", raw_airtemp_files[f])
    new_file <- gsub("\\/raw\\/", "/rotated/", new_file) #create new file name in Data/TAS/rotated folder
    rast <- terra::rast(raw_airtemp_files[f]) #load raster
    rast <- terra::rotate(rast, wopt = list(gdal = c("BIGTIFF=YES"))) #rotate raster (need bigtiff because massive raster)
    terra::writeCDF(rast, new_file, overwrite = TRUE) #save out
  }
parallel::stopCluster(cl)

##########################################################################################
#### Load rotated surface temperature (@2m) and crop ####
##########################################################################################

airtemp_files <- fs::dir_ls(
  path = c(
    "Data/TAS/rotated/highresSST-present-daily",
    "Data/TAS/rotated/highresSST-future-daily"
  ),
  glob = "*.nc",
  recurse = TRUE
) #list all .nc data files in the rotated folder

cl <- parallel::makeCluster(2)
doParallel::registerDoParallel(cl)

airtemp <- foreach::foreach(
  i = seq_along(airtemp_files),
  .combine = "rbind",
  .packages = c("terra", "dplyr", "tidyr"),
  .export = c("colony_locs")
) %dopar% {

  rast <- terra::rast(airtemp_files[i]) #load rotated raster
  terra::values(rast) <- terra::values(rast) - 273.15 #convert from Kelvin to Celsius

  colony_vect <- terra::vect(colony_locs, geom = c("lon", "lat"), crs = "+proj=longlat +datum=WGS84")

  prj <- terra::crs(rast) #extract raster coordinate system
  pol <- terra::project(colony_vect, prj)

  airtemp_daily <- terra::extract(x = rast, y = pol) |>
    tidyr::pivot_longer(-ID, names_to = NULL, values_to = "airtemp")

  daily_airtemp <- data.frame(
    "ID" = airtemp_daily$ID,
    "date" = terra::time(rast),
    "airtemp" = airtemp_daily$airtemp
  )

  rownames(daily_airtemp) <- NULL

  return(
    daily_airtemp |>
      dplyr::mutate(date = as.Date(date)) |> #convert character date to Date class
      dplyr::arrange(date) |>
      dplyr::left_join(colony_locs, by = "ID")
  )

}

parallel::stopCluster(cl)

##########################################################################################
#### Summarise surface temperature to year ####
##########################################################################################

airtemp_yr <- airtemp |>
  dplyr::mutate(year = lubridate::year(date),
                 month = lubridate::month(date),
                 day = lubridate::day(date)) |>
  dplyr::mutate(season = dplyr::if_else(
    (month > arrival_month_mean & month < departure_month_mean) |
      (month == arrival_month_mean & day >= arrival_day_mean) |
      (month == departure_month_mean & day <= departure_day_mean),
    "breeding",
    "nonbreeding"
  )) |>
  dplyr::reframe(
    mean_airtemp = mean(airtemp, na.rm = TRUE),
    .by = c(species, colony, year, season)
  ) |>
  dplyr::mutate(colony = dplyr::if_else(colony == "Runde and Alesund", "Runde", colony)) |>
  dplyr::select(species, colony, season, year, mean_airtemp)

write.csv(airtemp_yr,"Data/TAS/OutputDat_mean_airtemp.csv", row.names = FALSE)
