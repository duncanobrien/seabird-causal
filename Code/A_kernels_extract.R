##########################################################################################
#### Preamble ####
##########################################################################################

library(dplyr)
library(sp)
library(adehabitatHR)
library(ggplot2)

arrival_dates <- readRDS("Data/Behaviour/BreedingSeasonStartEndDates.rds") |>
  subset(select = c(Species, Colony, ArrMean, DepMean)) |>
  setNames(c("species", "colony", "arrival_julian_mean","departure_julian_mean")) |>
  dplyr::mutate(species = ifelse(species %in% "Fratercula_arctica", "AtPu", "BlKi")) |>
  dplyr::mutate(colony = dplyr::case_when(
    colony %in% "Hjelmsoya" ~ "Hjelmsøya",
    colony %in% "Hornoya" ~ "Hornøya",
    colony %in% "Rost" ~ "Røst",
    colony %in% "Runde and Alesund" ~ "Runde and Ålesund",
    colony %in% "Bjornoya" ~ "Bjørnøya",
    TRUE ~ colony
  )) |> #need to standardise colony names with other files
  dplyr::mutate(arrival_date_mean = as.Date(arrival_julian_mean, origin = "2024-12-31")) |> #assume mean day is for a non-leapyear (2025 isn't a leap year) and that Jan 1st is day 1 (2024-12-31 is day 0)
  dplyr::mutate(arrival_date_mean = dplyr::if_else(colony == "Isfjorden", as.Date("2024-05-01"),arrival_date_mean)) |>
  dplyr::mutate(arrival_month_mean = lubridate::month(arrival_date_mean),
                 arrival_day_mean = lubridate::day(arrival_date_mean)) |>
  dplyr::mutate(departure_date_mean = as.Date(departure_julian_mean, origin = "2024-12-31")) |>
  dplyr::mutate(departure_month_mean = lubridate::month(departure_date_mean),
                departure_day_mean = lubridate::day(departure_date_mean))

AtPu_locs <- readRDS("Data/Behaviour/puffin_position_data.RDS") |>
  dplyr::mutate(date = as.Date(date_time),
                time = format(date_time, format = "%H:%M:%S")) |>
  dplyr::mutate(
    year = lubridate::year(date),
    month = lubridate::month(date),
    day = lubridate::day(date)
  ) |>
  dplyr::left_join(
    subset(
      arrival_dates,
      species %in% "AtPu",
      select = c(colony, arrival_day_mean, arrival_month_mean, departure_day_mean, departure_month_mean)
    ),
    by = c("colony")) |>
  dplyr::mutate(season = ifelse( #assign breeding season based upon days and months
    (month > arrival_month_mean & month < departure_month_mean) |
      (month == arrival_month_mean & day >= arrival_day_mean) |
      (month == departure_month_mean & day <= departure_day_mean),
    "breeding",
    "nonbreeding"
  )) |>
  subset(lat >=0) |> #drop erroneous measurements
  #dplyr::mutate(lat = ifelse(lat <0,abs(lat),lat)) |> #(?)negative latitudes are data entry error
  dplyr::mutate(species = "AtPu",
                colony_season = paste(colony, season, sep = "_"),
                colony_season_year = paste(colony, season, year, sep = "_"))

BlKi_locs <- readRDS("Data/Behaviour/kittiwake_position_data.RDS") |>
  dplyr::mutate(date = as.Date(date_time),
                time = format(date_time, format = "%H:%M:%S")) |>
  dplyr::mutate(
    year = lubridate::year(date),
    month = lubridate::month(date),
    day = lubridate::day(date)
  ) |>
  dplyr::left_join(
    subset(
      arrival_dates,
      species %in% "BlKi",
      select = c(colony, arrival_day_mean, arrival_month_mean, departure_day_mean, departure_month_mean)
    ),
    by = c("colony")) |>
  dplyr::mutate(season = ifelse(
    (month > arrival_month_mean & month < departure_month_mean) |
      (month == arrival_month_mean & day >= arrival_day_mean) |
      (month == departure_month_mean & day <= departure_day_mean),
    "breeding",
    "nonbreeding"
  )) |>
  subset(lat >=0) |> #drop erroneous measurements
  #dplyr::mutate(lat = ifelse(lat <0,abs(lat),lat)) |> #(?)negative latitudes are data entry error
  dplyr::mutate(species = "BlKi",
                colony_season = paste(colony, season, sep = "_"),
                colony_season_year = paste(colony, season, year, sep = "_"))

##########################################################################################
#### Estimate 50% distribution kernels for puffins ####
##########################################################################################

AtPu_kernels <- do.call("rbind", lapply(unique(AtPu_locs$colony_season), function(x) {
  sub_dat <- subset(AtPu_locs, species == "AtPu" & colony_season == x)

  coords <- sp::SpatialPointsDataFrame(sub_dat |>
                                         dplyr::select(lon, lat),
                                       sub_dat |>
                                         dplyr::select(species))

  kerneldata <- adehabitatHR::kernelUD(coords, h = "href", grid = 1000, extent = 1)

  kd <- adehabitatHR::getverticeshr(kerneldata, 50) |> #50% quantiles following defintion of 'core area'
    ggplot2::fortify() |>
    dplyr::mutate(
      species = "AtPu",
      colony = unique(sub_dat$colony),
      season = unique(sub_dat$season))

  return(kd)

}))

AtPu_kernels2 <- do.call("rbind", lapply(unique(AtPu_locs$colony_season_year), function(x) {
  print(x)
  sub_dat <- subset(AtPu_locs, species == "AtPu" & colony_season_year == x)

  coords <- sp::SpatialPointsDataFrame(sub_dat |>
                                         dplyr::select(lon, lat),
                                       sub_dat |>
                                         dplyr::select(species))

  kerneldata <- adehabitatHR::kernelUD(coords, h = "href", grid = 500, extent = 5)

  kd <- adehabitatHR::getverticeshr(kerneldata, 50) |> #50% quantiles following defintion of 'core area'
    ggplot2::fortify() |>
    dplyr::mutate(
      species = "AtPu",
      colony = unique(sub_dat$colony),
      season = unique(sub_dat$season),
      year = unique(sub_dat$year),
    )

  return(kd)

}))

##########################################################################################
#### Estimate 50% distribution kernels for kittiwakes ####
##########################################################################################

BlKi_kernels <- do.call("rbind", lapply(unique(BlKi_locs$colony_season), function(x) {
  sub_dat <- subset(BlKi_locs, species == "BlKi" & colony_season == x)

  coords <- sp::SpatialPointsDataFrame(sub_dat |>
                                         dplyr::select(lon, lat),
                                       sub_dat |>
                                         dplyr::select(species))

  kerneldata <- adehabitatHR::kernelUD(coords, h = "href", grid = 1000, extent = 1)

  kd <- adehabitatHR::getverticeshr(kerneldata, 50) |> #50% quantiles following defintion of 'core area'
    ggplot2::fortify() |>
    dplyr::mutate(
      species = "BlKi",
      colony = unique(sub_dat$colony),
      season = unique(sub_dat$season))

  return(kd)

}))

BlKi_kernels2 <- do.call("rbind", lapply(unique(BlKi_locs$colony_season_year), function(x) {
  print(x)
  sub_dat <- subset(BlKi_locs, species == "BlKi" & colony_season_year == x)

  if(NROW(sub_dat)<5) return()

  coords <- sp::SpatialPointsDataFrame(sub_dat |>
                                         dplyr::select(lon, lat),
                                       sub_dat |>
                                         dplyr::select(species))

  kerneldata <- adehabitatHR::kernelUD(coords, h = "href", grid = 1000, extent = 1)

  kd <- adehabitatHR::getverticeshr(kerneldata, 50) |> #50% quantiles following defintion of 'core area'
    ggplot2::fortify() |>
    dplyr::mutate(
      species = "BlKi",
      colony = unique(sub_dat$colony),
      season = unique(sub_dat$season),
      year = unique(sub_dat$year),
    )

  return(kd)

}))

##########################################################################################
#### Save out ####
##########################################################################################

write.csv(rbind(AtPu_kernels,BlKi_kernels),"Data/Behaviour/OutputDat_Kernel.csv", row.names = FALSE)
