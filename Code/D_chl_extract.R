##########################################################################################
#### Preamble ####
##########################################################################################
#https://data.marine.copernicus.eu/product/OCEANCOLOUR_GLO_BGC_L3_MY_009_107/download?dataset=c3s_obs-oc_glo_bgc-plankton_my_l3-multi-4km_P1D_202303
#mg/m3
library(CopernicusMarine)
library(terra)
library(foreach)

cms_product_details("OCEANCOLOUR_GLO_BGC_L3_MY_009_107",
                    "c3s_obs-oc_glo_bgc-plankton_my_l3-multi-4km_P1D")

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

foraging_polys <- read.csv("Data/Behaviour/OutputDat_Kernel.csv") |>
  dplyr::group_by(species, colony, season) |>
  dplyr::group_split()

sea_pol <- terra::vect("Data/SST/GOaS_v1_20211214/goas_v01.shp") #load global ocean shapefiles so land can be masked out of foraging kernels
sea_pol <- terra::wrap(terra::subset(
  sea_pol,
  sea_pol$name %in% c("Arctic Ocean", "North Atlantic Ocean")
)) #wrap to be passed to parallel processes

##########################################################################################
#### Load plankton and crop ####
##########################################################################################
merge_polys <- TRUE #boolean to indicate whether separate polygons should be pooled or not
download_path <- "/Users/ul20791/Downloads/chl_nc2" #specify temporary download path for chlorophyll data. Will be periodically removed

stac_files <- CopernicusMarine::cms_list_stac_files(
    "OCEANCOLOUR_GLO_BGC_L3_MY_009_107",
    "c3s_obs-oc_glo_bgc-plankton_my_l3-multi-4km_P1D") |> #identify dataset to download
  dplyr::rowwise() |>
  dplyr::mutate(year = strsplit(current_path,"/")[[1]][4]) |> #classify by year
  dplyr::ungroup() |>
  dplyr::group_split(year) #and split to minimise memory load

mean_chl <- lapply(seq_along(stac_files)[23:28],function(yr){

  if(!dir.exists(file.path(download_path)) & download_path != ""){
    dir.create(file.path(download_path)) #create download folder if doesn't exist
  }

  #download chlorophyl data
  CopernicusMarine::cms_download_stac(stac_files[[yr]], file.path(download_path), overwrite=TRUE)

  ncs <- fs::dir_ls(
    path = download_path,
    glob = "*.nc",
    recurse = TRUE
  ) #list downloaded files


  rast <- tryCatch(terra::rast(ncs)["CHL"],
                   warning = function(w) conditionMessage(w)) #extract just chlorophyll data

  if(!inherits(rast,"SpatRaster")){ #certain .nc files are corrupted and we don't know which
    error_files <- gsub(".*[\\`]([^\\']+)[\\'].*", "\\1", rast) #so we extract the reported failing files

    rast <- tryCatch(terra::rast(grep(error_files,ncs,value = TRUE, invert = TRUE))["CHL"],
                     warning = function(w) conditionMessage(w)) #and rerun the loading without that file

    while(!inherits(rast,"SpatRaster")){ #if more than one corrupted file found, repeat the process
      error_files <- paste(error_files,c(gsub(".*[\\`]([^\\']+)[\\'].*", "\\1", rast)),sep ="|")

      rast <- tryCatch(terra::rast(grep(error_files,ncs,value = TRUE, invert = TRUE))["CHL"],
                       warning = function(w) conditionMessage(w)) #extract just chlorophyll data

    }
    names(rast) <- grep(error_files,ncs,value = TRUE, invert = TRUE) #rename layers using filenames so we can filter later on

  }else{
    names(rast) <- ncs
    }

  out <- foreach::foreach( #loop extract by foraging polygons
    i =  seq_along(foraging_polys),
    .combine = "rbind",
    .packages = c("terra", "dplyr", "tidyr"),
    .export = c("merge_polys", "sea_pol", "rast")
  ) %do% {

    poly <- foraging_polys[[i]]

    p <- cbind(id = as.numeric(factor(poly$group)),
               x = poly$long,
               y = poly$lat)
    pp <- terra::vect(p, "polygons", crs = "+proj=longlat +datum=WGS84") #create polygon from kernel coordinates and project into longlat coordinates

    prj <- terra::crs(rast) #extract raster coordinate system
    pol <- terra::project(pp, prj) #project polygon(s) to a shared crs
    spol <- terra::project(terra::unwrap(sea_pol), prj) #project polygon(s) to a shared crs

    masked_pol <- terra::intersect(spol, pol)

    chl_daily <- terra::extract(x = rast, y = pol, fun = mean, na.rm = TRUE) |>
      tidyr::pivot_longer(-ID, names_to = NULL, values_to = "mean_chl") |>
      dplyr::mutate(mean_chl = dplyr::if_else(is.nan(mean_chl),0,mean_chl)) #if no chlorophyll observed in kernel, assume is equal to 0

    daily_chl <- data.frame(
      "ID" = chl_daily$ID,
      "date" = terra::time(rast),
      "mean_chl" = chl_daily$mean_chl
    )

    rownames(daily_chl) <- NULL

    return(
      daily_chl |>
        dplyr::mutate(date = as.Date(date),
                      species = unique(poly$species),
                      colony = unique(poly$colony),
                      season = unique(poly$season)) |> #convert character date to Date class
        dplyr::arrange(date)
    )

  }

  chl_yr <- out |>
    dplyr::mutate(year = as.numeric(format(date, "%Y"))) |>
    dplyr::reframe(
      mean_chl = mean(mean_chl, na.rm = TRUE),
      .by = c(species, colony, season, year)
    )

  write.csv(chl_yr,paste0("Data/CHL/OutputDat_mean_chl",yr,".csv"), row.names = FALSE)

  unlink(paste(download_path),recursive = TRUE) #remove all downloaded .nc files

  return(out)
}) |>
  do.call("rbind",args = _)

##########################################################################################
#### Summarise chlorophyll to year ####
##########################################################################################

chl_yr <- lapply(fs::dir_ls(
  path =  "Data/CHL",
  glob = "*.csv"),read.csv) |>
  do.call("rbind",args = _) |>
  `rownames<-`(NULL) |>
  dplyr::arrange(species, colony, season, year)
