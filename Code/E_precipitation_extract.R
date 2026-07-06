##########################################################################################
#### Preamble ####
##########################################################################################
#https://cds.climate.copernicus.eu/datasets/derived-era5-single-levels-daily-statistics?tab=overview
#https://doi.org/10.24381/cds.4991cf48
library(terra)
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
      colony == "Runde and Alesund" ~ "Runde",
      colony == "Bjørnøya" ~ "Bjornoya",
      TRUE ~ colony
    )
  )  |> #clean colony names to be consistent across dataframes
  dplyr::mutate(
    arrival_date_mean = as.Date(arrival_julian_mean, origin = "2024-12-31"),
    #assume mean day is for a non-leapyear (2025 isn't a leap year) and that Jan 1st is day 1 (2024-12-31 is day 0)
    #arrival_date_mean = dplyr::if_else(colony == "Isfjorden", as.Date("2024-05-01"),arrival_date_mean),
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
      colony == "Runde and Ålesund" ~ "Runde",
      colony == "Bjørnøya" ~ "Bjornoya",
      TRUE ~ colony
    )
  )  |> #clean colony names to be consistent across dataframes
  dplyr::rename(lon = col_lon, lat = col_lat) |>
  dplyr::mutate(ID = 1:dplyr::n()) |>
  dplyr::left_join(arrival_dates, by = c("species", "colony"))

##########################################################################################
#### Load  precipitation (m; var = total_precipitation) and crop ####
##########################################################################################

precip_files <- fs::dir_ls(
  path = "Data/Precipitation",
  glob = "*.nc",
  recurse = TRUE
) #list all .nc data files in the rotated folder

cl <- parallel::makeCluster(4)
doParallel::registerDoParallel(cl)

precipitation <- foreach::foreach(
  i = seq_along(precip_files),
  .combine = "rbind",
  .packages = c("terra", "dplyr", "tidyr"),
  .export = c("colony_locs")
) %dopar% {

  rast <- terra::rast(precip_files[i]) #load rotated raster

  colony_vect <- terra::vect(colony_locs, geom = c("lon", "lat"), crs = "+proj=longlat +datum=WGS84")

  prj <- terra::crs(rast) #extract raster coordinate system
  pol <- terra::project(colony_vect, prj)

  precip <- terra::extract(x = rast, y = pol) |>
    tidyr::pivot_longer(-ID, names_to = NULL, values_to = "total_precipitation")

  daily_precip <- data.frame(
    "ID" = precip$ID,
    "date" = terra::time(rast),
    "total_precipitation" = precip$total_precipitation
  )

  rownames(daily_precip) <- NULL

  return(
    daily_precip |>
      dplyr::mutate(date = as.Date(date)) |> #convert character date to Date class
      dplyr::arrange(date) |>
      dplyr::left_join(colony_locs, by = "ID")
  )

}

parallel::stopCluster(cl)

##########################################################################################
#### Summarise precipitation to year ####
##########################################################################################

precipitation_daily <- precipitation |>
  dplyr::mutate(
    year = lubridate::year(date),
    month = lubridate::month(date),
    day = lubridate::day(date)
  ) |>
  dplyr::mutate(season = ifelse( #assign breeding season based upon days and months
    (month > arrival_month_mean & month < departure_month_mean) |
      (month == arrival_month_mean & day >= arrival_day_mean) |
      (month == departure_month_mean & day <= departure_day_mean),
    "breeding",
    "nonbreeding"
  ),
  .by = c("species","colony"))

precipitation_yr <- precipitation_daily |>
  dplyr::filter(season == "breeding") |>
  dplyr::mutate(year = lubridate::year(date),
                 month = lubridate::month(date),
                 day = lubridate::day(date)) |>
  dplyr::mutate(total_precipitation = total_precipitation * 1000) |> #convert m/day to mm/day
  dplyr::reframe(
    mean_total_precipitation = mean(total_precipitation, na.rm = TRUE),
    total_precipitation = sum(total_precipitation, na.rm = TRUE),
    .by = c(species, colony, year, season)
  ) |>
  dplyr::select(species, colony, season, year, mean_total_precipitation, total_precipitation)

saveRDS(precipitation_daily,"Data/Precipitation/OutputDat_mean_precip_daily.RDS")
write.csv(precipitation_yr,"Data/Precipitation/OutputDat_mean_precip.csv", row.names = FALSE)
