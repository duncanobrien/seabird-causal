##########################################################################################
#### Preamble ####
##########################################################################################

library(dplyr)
library(terra)
load("Data/Fishery/fdir_areas.rda")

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

main_areas <- terra::vect(fdir_main_areas) #convert sf polygons to terra SpatVector
sub_areas <- terra::vect(fdir_sub_areas)

##########################################################################################
#### Clean fishery data ####
##########################################################################################

fish_files <- fs::dir_ls(path = "Data/Fishery/", regexp = "summert.*\\.csv")

fisheries <- do.call("rbind", lapply(
  fish_files,
  FUN = function(file) {
    pre_2000 <- grepl("1989\\_1999", file) #boolean whether pre 2000s dataset
    read.csv(file, sep = ";") |>
      setNames(
        c(
          "year",
          "fishery_area",
          "location",
          "code",
          "fish_species",
          "vessel_nationality",
          "total_catch"
        )
      ) |> #rename to english colnames
      dplyr::mutate(year =  if (pre_2000) { #pre 2000s data missing century. Need to do alternative ifelse because length(pre_2000) != length(year)
        year +
          1900
      } else{
        year
      }) |> #pre 2000s data missing century
      dplyr::mutate(fish_species =  if (pre_2000) {
        dplyr::case_when(
          #convert species names to english differentially depending on whether pre/post 2000
          fish_species == "Lodde" ~ "capelin",
          fish_species == "Strømsild/Vassild" ~ "argentine",
          fish_species == "Tobis og annen sil" ~ "sandeel",
          fish_species == "Sild" ~ "herring"
        )
      } else{
        dplyr::case_when(
          fish_species == "Barentshavslodde" ~ "barents sea capelin",
          fish_species == "Strømsild/Vassild" ~ "argentine",
          fish_species == "Tobis og annen sil" ~ "sandeel",
          fish_species == "Annen_sild" ~ "other herring",
          fish_species == "Norsk vårgytende sild" ~ "norwegian spring herring",
          fish_species == "Lodde - Island/Ø Grønl./Jan M" ~ "iceland capelin"
        )
      }) |>
      dplyr::mutate(total_catch = gsub(",00E", "e", total_catch)) |> #convert problematic numbers to parseable form
      dplyr::mutate(total_catch = ifelse(
        grepl("^[0-9]+\\.[A-Za-z]+$|^[A-Za-z]+\\.[0-9]+$", total_catch),
        NA,
        total_catch
      )) |> #convert dates in total_catch (e.g 09.mai) to NA
      dplyr::mutate(total_catch = as.numeric(total_catch)) |>
      dplyr::reframe( #sum catch by year, zone and grouping
        total_catch = sum(total_catch, na.rm = TRUE),
        .by = c(
          year,
          fishery_area,
          location,
          code,
          fish_species,
          vessel_nationality
        )
      ) |>
      tidyr::drop_na(fishery_area, location) #if no fishing data for a zone, drop the zone
  }
)) |>
  tibble::remove_rownames()

##########################################################################################
#### Clean ICES data ####
##########################################################################################

ices_files <- fs::dir_ls(path = "Data/Fishery/", regexp = "ICES.*\\.csv")[1:2]

ices <- do.call("rbind", lapply(
  ices_files,
  FUN = function(file) {
    file_info <- gsub("Data/Fishery/|ICES_ssb_|.csv", "", file)
   read.csv(file, sep = ";") |>
      janitor::clean_names() |>
      dplyr::mutate(fish_species = file_info) |>
      dplyr::select(year,dplyr::contains("ssb"),fish_species) |>
      dplyr::rename(ssb = dplyr::contains("ssb"))
  })) |>
  tibble::remove_rownames()

##########################################################################################
#### Load foraging kernels and compare to fishing zones ####
##########################################################################################

colony_fishing_int <- read.csv("Data/Behaviour/OutputDat_Kernel.csv") |>
  dplyr::group_by(species, colony, season) |>
  dplyr::group_modify( ~ {
    p <- cbind(id = as.numeric(factor(.x$group)),
               x = .x$long,
               y = .x$lat) #convert lat-long to polygon
    pp <- terra::vect(p, "polygons", crs = my_wkt) #create polygon from kernel coordinates and project into longlat coordinates
    pol <- terra::project(pp, terra::crs(sub_areas))

    if(.y$season == "breeding"){ #intersect breeding season kernels with fishery location, and nonbreeding kernels with main fishery area as wider error
      terra::relate(pol, main_areas, "intersects") |>
        as.data.frame() |>
        setNames(main_areas$main_area) |>
        tidyr::pivot_longer(dplyr::everything(), names_to = "fishery_area",values_to = "intersect_kernel") |>
        dplyr::mutate(fishery_area = as.numeric(fishery_area)) |> #identify whether fishing area intersects with foraging polygon
        subset(intersect_kernel == TRUE) |>
        dplyr::left_join(fisheries |>
                           dplyr::select(-location), relationship = "many-to-many", by = c("fishery_area"))
    }else if(.y$season == "nonbreeding"){
      terra::relate(pol, main_areas, "intersects") |>
        as.data.frame() |>
        setNames(main_areas$main_area) |>
        tidyr::pivot_longer(dplyr::everything(), names_to = "fishery_area",values_to = "intersect_kernel") |>
       dplyr::mutate(fishery_area = as.numeric(fishery_area)) |> #identify whether fishing area intersects with foraging polygon
       subset(intersect_kernel == TRUE) |>
       dplyr::left_join(fisheries |>
                          dplyr::select(-location), relationship = "many-to-many", by = c("fishery_area"))  #merge catch data by fishery zone

        }
  }) |>
  dplyr::ungroup()

##########################################################################################
#### Save out ####
##########################################################################################

fish_catch <- colony_fishing_int |>
  dplyr::mutate( #rename colonies for consistency across datasets
    colony = dplyr::case_when(
      colony == "Hjelmsøya" ~ "Hjelmsoya",
      colony == "Hornøya" ~ "Hornoya",
      colony == "Røst" ~ "Rost",
      colony == "Runde and Ålesund" ~ "Runde",
      colony == "Bjørnøya" ~ "Bjornoya",
      TRUE ~ colony
    )
  ) |>
  tidyr::drop_na(fish_species) |> #drop zones with no fishing data
  dplyr::mutate(fish_species = dplyr::case_when( #rename fish species in to larger groups
    #grepl("argentine",fish_species) ~ "herring", #add argentine to herring group
    grepl("capelin",fish_species) ~ "capelin",
    grepl("herring",fish_species) ~ "herring",
    grepl("sandeel",fish_species) ~ "sandeel",
    TRUE ~ fish_species
  )) |>
  dplyr::reframe(total_catch = sum(total_catch,na.rm = TRUE),
                 .by = c(species,colony,season,year,fish_species)) |> #total catch per year, fish species and bird population season
  dplyr::mutate(min_year = min(year),
                max_year = max(year)) |>
  dplyr::group_by(species,colony,season,fish_species) |>
  tidyr::complete(year = min(min_year):max(max_year)) |> #reintroduce missing years
  dplyr::ungroup() |>
  dplyr::select(-c(min_year,max_year)) |>
  dplyr::mutate(total_catch = tidyr::replace_na(total_catch,0)) |> #missing years are where 0 catch
  dplyr::left_join(ices, by = c("fish_species","year")) |>
  subset(!fish_species %in% c("sandeel","argentine")) |>
  dplyr::mutate(std_catch = total_catch/ssb)

write.csv(fish_catch,"Data/Fishery/OutputDat_TotCatch.csv", row.names = FALSE)
write.csv(colony_fishing_int,"Data/Fishery/OutputDat_TotCatch_raw.csv", row.names = FALSE)
