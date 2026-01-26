##########################################################################################
#### Preamble ####
##########################################################################################
#https://cds.climate.copernicus.eu/
#https://esgf-metagrid.cloud.dkrz.de/search?project=CMIP6&activeFacets=%7B%22frequency%22%3A%22day%22%2C%22experiment_id%22%3A%5B%22highresSST-future%22%2C%22highresSST-present%22%5D%2C%22source_id%22%3A%22CNRM-CM6-1-HR%22%2C%22variant_label%22%3A%22r1i1p1f2%22%2C%22variable_id%22%3A%5B%22pr%22%2C%22tas%22%2C%22ts%22%2C%22sfcWind%22%5D%7D
#present HadISST2.2.0.0 1/4 degree SST and sea-ice forcing dataset
#future projections @ SSP585 forcing (https://highresmip.org/experiments/experiment_cmip6/)
#Flanders Marine Institute (2021). Global Oceans and Seas, version 1. Available online at https://www.marineregions.org/. https://doi.org/10.14284/542
library(terra)
library(ncdf4)
library(foreach)
library(dplyr)

foraging_polys <- read.csv("Data/Behaviour/OutputDat_Kernel.csv") |>
  dplyr::group_by(species, colony, season) |>
  dplyr::group_split()

##########################################################################################
#### Load daily Wind and rotate ####
##########################################################################################

raw_wind_files <- fs::dir_ls(
  path = c(
    "Data/Wind/raw/highresSST-present-daily",
    "Data/Wind/raw/highresSST-future-daily"
  ),
  glob = "*.nc",
  recurse = TRUE
) #list all data files with `target_year` suffix

#Need to rotate the CMIP6 rasters in to -180:180 longitude rather than 0:360 longitude.
#Due to the number of dates, this stage is very slow. Therefore we parallelise and save
#the rotated files for use downstream
cl <- parallel::makeCluster(2)
doParallel::registerDoParallel(cl)

foreach::foreach(f = seq_along(raw_wind_files), .packages = c("terra")) %dopar%
  {
    new_file <- gsub("\\.nc$", "_rotated.nc", raw_wind_files[f])
    new_file <- gsub("\\/raw\\/", "/rotated/", new_file) #create new file name in Data/SST/rotated folder
    rast <- terra::rast(raw_wind_files[f]) #load raster
    rast <- terra::rotate(rast,  wopt = list(gdal = c("BIGTIFF=YES"))) #rotate raster
    terra::writeCDF(rast, new_file, overwrite = TRUE) #save out
  }
parallel::stopCluster(cl)

##########################################################################################
#### Load rotated Wind and crop ####
##########################################################################################

wind_files <- fs::dir_ls(
  path = c(
    "Data/Wind/rotated/highresSST-present-daily",
    "Data/Wind/rotated/highresSST-future-daily"
  ),
  glob = "*.nc",
  recurse = TRUE
) #list all .nc data files in the rotated folder

sea_pol <- terra::vect("Data/SST/GOaS_v1_20211214/goas_v01.shp") #load global ocean shapefiles so land can be masked out of foraging kernels
sea_pol <- terra::wrap(terra::subset(
  sea_pol,
  sea_pol$name %in% c("Arctic Ocean", "North Atlantic Ocean")
)) #wrap to be passed to parallel processes

loop_grid <- expand.grid("raster" = seq_along(wind_files),
                         "poly" = seq_along(foraging_polys)) #define combinations of rasters and range polygons

merge_polys <- TRUE #boolean to indicate whether separate polygons should be pooled or not

cl <- parallel::makeCluster(4)
doParallel::registerDoParallel(cl)

wind <- foreach::foreach(
  i = 1:NROW(loop_grid),
  .combine = "rbind",
  .packages = c("terra", "dplyr", "tidyr"),
  .export = c("merge_polys", "sea_pol")
) %dopar% {
  rast <- terra::rast(wind_files[loop_grid[i, 1]]) #load rotated raster

  poly <- foraging_polys[[loop_grid[i, 2]]]

  p <- cbind(id = as.numeric(factor(poly$group)),
             x = poly$long,
             y = poly$lat)
  pp <- terra::vect(p, "polygons", crs = "+proj=longlat +datum=WGS84") #create polygon from kernel coordinates and project into longlat coordinates

  prj <- terra::crs(rast) #extract raster coordinate system
  pol <- terra::project(pp, prj) #project polygon(s) to a shared crs
  spol <- terra::project(terra::unwrap(sea_pol), prj) #project polygon(s) to a shared crs

  masked_pol <- terra::intersect(spol, pol)
  #pol <- terra::project(terra::unwrap(wrapped_poly), prj) #project polygon(s) to a shared crs

  if (isFALSE(merge_polys)) {
    wind_mean <- terra::extract(rast, masked_pol, fun = mean) |>
      tidyr::pivot_longer(-ID, names_to = NULL, values_to = "mean_wind") #estimate mean/sd/cv for the polygon(s)
    wind_max <- terra::extract(rast, masked_pol, fun = max) |>
      tidyr::pivot_longer(-ID, names_to = NULL, values_to = "max_wind")

    daily_wind <- data.frame(
      "polygon" = wind_mean$ID,
      "date" = terra::time(rast),
      "mean_wind" = wind_mean$mean_wind,
      "max_wind" = wind_max$max_wind
    )
  } else if (isTRUE(merge_polys)) {
    rcrop <- terra::crop(rast, masked_pol, mask = TRUE) #mask the raster to the polygon(s)
    mean_poly <- apply(terra::values(rcrop), 2, mean, na.rm = TRUE) #estimate mean/sd/cv across the merged polygon(s)
    max_poly <-  apply(terra::values(rcrop), 2, max, na.rm = TRUE)

    daily_wind <- data.frame(
      "date" = terra::time(rcrop),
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
        season = unique(poly$season)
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

wind_yr <- wind |>
  dplyr::mutate(year = as.numeric(format(date, "%Y"))) |>
  dplyr::reframe(
    mean_wind = mean(mean_wind, na.rm = TRUE),
    max_wind = mean(max_wind, na.rm = TRUE),
    .by = c(species, colony, season, year)
  )

write.csv(wind_yr,"Data/Wind/OutputDat_mean_wind.csv", row.names = FALSE)
