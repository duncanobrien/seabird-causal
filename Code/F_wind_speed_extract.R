##########################################################################################
#### Preamble ####
##########################################################################################
#https://cds.climate.copernicus.eu/datasets/derived-era5-single-levels-daily-statistics?tab=overview
#https://doi.org/10.24381/cds.4991cf48
library(terra)
library(foreach)
library(dplyr)

my_wkt = 'PROJCS["Lambert_Azimuthal_Equal_Area",
 GEOGCS["GCS_WGS_1984",
  DATUM["D_WGS_1984",
   SPHEROID["WGS_1984",6378137.0,298.257223563]],
  PRIMEM["Greenwich",0.0],
  UNIT["Degree",0.0174532925199433]],
 PROJECTION["Lambert_Azimuthal_Equal_Area"],
 PARAMETER["False_Easting",0.0],
 PARAMETER["False_Northing",0.0],
 PARAMETER["Central_Meridian",22.0],
 PARAMETER["Latitude_Of_Origin",70.0],
 UNIT["Meter",1.0]]'

foraging_polys <- read.csv("Data/Behaviour/OutputDat_Kernel.csv") |>
  dplyr::group_by(species, colony, season) |>
  dplyr::group_split()

##########################################################################################
#### Unzip all downloaded files ####
##########################################################################################

zip_files <- fs::dir_ls(
  path = "Data/Wind",
  glob = "*.zip",
  recurse = TRUE
) #list all .nc data files in the rotated folder

#unzip files and create new monthly folders
sapply(zip_files,function(x){
  new_folder <- gsub(".zip","",x)
  unzip(x, exdir = new_folder)
  unlink(x,recursive = T)
  })

##########################################################################################
#### Load rotated wind (m/s; var = instantaneous_10m_wind_gust) and crop ####
##########################################################################################

wind_files <- fs::dir_ls(
  path = "Data/Wind",
  recurse = FALSE
) #list all .nc data files in the rotated folder

loop_grid <- expand.grid("raster" = seq_along(wind_files),
                         "poly" = seq_along(foraging_polys)) #define combinations of rasters and range polygons

merge_polys <- TRUE #boolean to indicate whether separate polygons should be pooled or not

cl <- parallel::makeCluster(4)
doParallel::registerDoParallel(cl)

wind <- foreach::foreach(
  i = 1:NROW(loop_grid),
  .combine = "rbind",
  .packages = c("terra", "dplyr", "tidyr"),
  .export = c("merge_polys")
) %dopar% {
  r_files <-  fs::dir_ls(
    path = wind_files[loop_grid[i, 1]],
    glob = "*.nc"
  )
  rast_u <- terra::rast(grep("10m_u_component",r_files,value = TRUE)) #load u raster
  rast_v <- terra::rast(grep("10m_v_component",r_files,value = TRUE)) #load v raster

  terra::values(rast_u) <- sqrt(terra::values(rast_u)^2 + terra::values(rast_v)^2) #update u raster values with average windspeed

  poly <- foraging_polys[[loop_grid[i, 2]]]

  p <- cbind(id = as.numeric(factor(poly$group)),
             x = poly$long,
             y = poly$lat)
  pp <- terra::vect(p, "polygons", crs = my_wkt) #create polygon from kernel coordinates and project into longlat coordinates

  prj <- terra::crs(rast_u) #extract raster coordinate system
  pol <- terra::project(pp, prj) #project polygon(s) to a shared crs

  if (isFALSE(merge_polys)) {
    wind_mean <- terra::extract(rast_u, pol, fun = mean) |>
      tidyr::pivot_longer(-ID, names_to = NULL, values_to = "mean_wind") #estimate mean/sd/cv for the polygon(s)
    wind_max <- terra::extract(rast_u, pol, fun = max) |>
      tidyr::pivot_longer(-ID, names_to = NULL, values_to = "max_wind")

    daily_wind <- data.frame(
      "polygon" = wind_mean$ID,
      "date" = terra::time(rast_u),
      "mean_wind" = wind_mean$mean_wind,
      "max_wind" = wind_max$max_wind
    )
  } else if (isTRUE(merge_polys)) {
    rcrop <- terra::crop(rast_u, pol, mask = FALSE) #mask the raster to the polygon(s)
    rmask <- terra::mask(rcrop, pol, touches = FALSE)
    mean_poly <- apply(terra::values(rmask), 2, mean, na.rm = TRUE) #estimate mean/sd/cv across the merged polygon(s)
    max_poly <-  apply(terra::values(rmask), 2, max, na.rm = TRUE)

    daily_wind <- data.frame(
      "date" = terra::time(rmask),
      "mean_wind" = mean_poly,
      "max_wind" = max_poly
    )
  }

  rownames(daily_wind) <- NULL

  return(
    daily_wind |>
      dplyr::mutate(
        date = as.Date(date),
        species = unique(poly$species),
        colony = unique(poly$colony),
        kernel = unique(poly$season)
      ) |> #convert character date to Date class
      dplyr::arrange(date)
  )
} |>
  dplyr::mutate(
    colony = dplyr::case_when(
      colony == "Hjelmsøya" ~ "Hjelmsoya",
      colony == "Hornøya" ~ "Hornoya",
      colony == "Røst" ~ "Rost",
      colony == "Runde and Ålesund" ~ "Runde",
      colony == "Bjørnøya" ~ "Bjornoya",
      TRUE ~ colony
    )
  )

parallel::stopCluster(cl)

##########################################################################################
#### Summarise Wind to year  ####
##########################################################################################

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
    arrival_month_mean = lubridate::month(arrival_date_mean),
    arrival_day_mean = lubridate::day(arrival_date_mean),
    departure_date_mean = as.Date(departure_julian_mean, origin = "2024-12-31"),
    departure_month_mean = lubridate::month(departure_date_mean),
    departure_day_mean = lubridate::day(departure_date_mean)
  )

wind_daily <- wind |>
  dplyr::mutate(
    year = lubridate::year(date),
    month = lubridate::month(date),
    day = lubridate::day(date)
  ) |>
  dplyr::left_join(
    subset(
      arrival_dates,
      select = c(species, colony, arrival_day_mean, arrival_month_mean, departure_day_mean, departure_month_mean)
    ),
    by = c("species","colony")) |>
  dplyr::mutate(season = ifelse( #assign breeding season based upon days and months
    (month > arrival_month_mean & month < departure_month_mean) |
      (month == arrival_month_mean & day >= arrival_day_mean) |
      (month == departure_month_mean & day <= departure_day_mean),
    "breeding",
    "nonbreeding"
  ),
  .by = c("species","colony"))

wind_yr <- wind_daily |>
  dplyr::filter(kernel == season) |>
  dplyr::mutate(year_season = dplyr::if_else(((month > departure_month_mean) |
                                 (month == departure_month_mean & day > departure_day_mean)),
                                 year + 1,
                                 year),
                .by = c(species, colony, kernel)) |>
  dplyr::reframe(
    mean_wind = mean(mean_wind, na.rm = TRUE),
    max_wind = mean(max_wind, na.rm = TRUE),
    .by = c(species, colony, kernel, year_season)
  ) |>
  dplyr::rename(season = kernel, year = year_season)

saveRDS(wind_daily,"Data/Wind/OutputDat_mean_wind_daily.RDS")
write.csv(wind_yr,"Data/Wind/OutputDat_mean_wind.csv", row.names = FALSE)
