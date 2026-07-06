##########################################################################################
#### Preamble ####
##########################################################################################

library(dplyr)
library(tidyr)
library(fs)
library(tibble)
library(janitor)
library(lubridate)
library(readxl)

##########################################################################################
#### Abundance ####
##########################################################################################

lookup_vec <- c(
  year = "krykkje",
  year = "ar",
  year = "a_r",
  est_count = "antall",
  est_count = "antall_kyst",
  site_number = "feltnr_lok",
  site_number = "dellokalitet_nr",
  colony = "keysite",
  colony = "superloc_keysite",
  species = "artsnavn_no_art"
)

abundance_isf <- readxl::read_excel("Data/Abundances/Isfjorden_BlKi_count.xlsx") |>
  janitor::row_to_names(row_number = 1) |> #remove excess row
  janitor::clean_names() |>
  dplyr::rename(dplyr::any_of(lookup_vec)) |> #rename columns using the `lookup_vec`
  dplyr::mutate(year = as.numeric(year)) |>
  dplyr::mutate(colony = "Isfjorden", species =  "BlKi") |> #using file name, label colony and species
  dplyr::mutate(est_count = as.numeric(est_count), #convert from character to numeric
                site_number = 1) |> #add missing number of subsite - assumed singular subsite
  dplyr::reframe(
    tot_count = est_count,
    nsites = length(1:dplyr::n()),
    .by = c(species, colony, year)
  )

# abundance_rost <- readxl::read_excel("Data/Abundances/Krykkje overvåkingsdata Røst til Kate.xlsx") |>
#   janitor::row_to_names(row_number = 2) |> #set colnames as plot names
#   janitor::clean_names() |>
#   dplyr::slice(-1) |> #drop irrelevant row
#   dplyr::rename(year = na) |>
#   dplyr::select(year, k_viii, k_viii_2, skrent_a, skrent_b, k_ix, k_x, greger, tyvsoy) |> #only select estimates at certain plots
#   dplyr::mutate(dplyr::across(dplyr::everything(), ~as.numeric(.x))) |>
#   tidyr::pivot_longer(-year, names_to = "site_number", values_to = "est_count") |>
#   tidyr::drop_na(est_count) |>
#   dplyr::mutate(colony = "Røst", species = "BlKi") |> #using file name, label colony and species
#   dplyr::reframe(
#     tot_count = sum(est_count,na.rm = FALSE),
#     nsites = length(1:dplyr::n()),
#     .by = c(species, colony, year)
#   ) |>
#   subset(year >= 1982) #subset following Tycho's advice

abundance_rost <- readxl::read_excel("Data/Abundances/Krykkje overvåkingsdata Røst til Kate.xlsx") |>
  janitor::row_to_names(row_number = 2) |> #set colnames as plot names
  janitor::clean_names() |>
  dplyr::slice(-1) |> #drop irrelevant row
  dplyr::rename(year = na) |>
  dplyr::select(year, k_i, k_ii, k_iii, k_iv, k_v, k_xii, k_xiii, k_viii, k_viii_2, skrent_a, skrent_b, k_ix, k_x, greger, tyvsoy) |> #only select estimates at certain plots
  dplyr::mutate(dplyr::across(dplyr::everything(), ~as.numeric(.x)))|>
  dplyr::rowwise() |>
  dplyr::mutate(vedoy = sum(k_i, k_ii, k_iii, k_iv, k_v, k_xii, na.rm = TRUE),
                n_vedoy = length(!is.na(c(k_i, k_ii, k_iii, k_iv, k_v, k_xii))),
                harbour = sum(k_viii, k_viii_2, skrent_a, skrent_b, k_ix, k_x, greger, tyvsoy, na.rm = TRUE),
                n_harbour = length(!is.na(c(k_viii, k_viii_2, skrent_a, skrent_b, k_ix, k_x, greger, tyvsoy)))) |>
  dplyr::mutate(total = sum(vedoy,harbour),
                n_total = sum(n_vedoy,n_harbour)) |>
  dplyr::mutate(ref_sample = 17296/408) |> #true abundance divided by sampled abundance on Vedoy
  dplyr::mutate(vedoy_weight = (vedoy*(ref_sample*n_vedoy/(ref_sample*n_vedoy+n_harbour))),
                harbour_weight = (harbour*(n_harbour/(ref_sample*n_vedoy+n_harbour))),
                tot_count = vedoy_weight + harbour_weight,
                nsites = sum(n_vedoy,n_harbour)) |>
  dplyr::mutate(vedoy_contr = vedoy_weight/tot_count,
                harbour_contr = harbour_weight/tot_count) |>
  dplyr::ungroup() |>
  dplyr::mutate(tot_count = round(tot_count, digits = 0)) |> #convert weighted average to integer
  dplyr::mutate(colony = "Røst", species = "BlKi") |>
  subset(year >= 1988) #subset following Tycho's advice

abundances <- read.csv("Data/Abundances/SEAPOP_Abundances_forMultiStress_noDupl.csv") |>
  janitor::clean_names() |>
  dplyr::rename(dplyr::any_of(lookup_vec)) |> #rename columns using the `lookup_vec`
  dplyr::mutate(
    species = dplyr::case_when(
      species == "Lunde" ~ "AtPu",
      species == "Krykkje" ~ "BlKi",
      TRUE ~ NA
    )
  ) |>
  dplyr::reframe(
    tot_count = sum(est_count, na.rm = TRUE),
    nsites = length(1:dplyr::n()),
    .by = c(species, colony, year)
  ) |> #(?) sum counts across subsites (estimate spatial area too)
  subset(interaction(species, colony) != "BlKi.Røst") |> #drop Rost kittiwakes as we're using a different dataset
  dplyr::bind_rows(abundance_isf, abundance_rost |>
                     dplyr::select(species,colony,year,tot_count,nsites)) |> #add colonies with separate data files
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

##########################################################################################
#### Behaviour ####
##########################################################################################

behav_prop_files <- fs::dir_ls(path = "Data/Behaviour/", regexp = "OutputDat_Behav.*(AtPu|BlKi)\\.RDS")

behaviour_prop <- do.call("rbind", lapply(
  behav_prop_files,
  FUN = function(file) {
    readRDS(file) |>
      dplyr::mutate(year = as.numeric(format(date, format = "%Y"))) |>
      dplyr::mutate(species = strsplit(file, "_")[[1]][3]) |>
      dplyr::mutate(species = gsub("\\.RDS", "", species)) |>
      dplyr::rename(sex = latest_sex) |>
      dplyr::mutate(sex = dplyr::case_when(sex == "male" ~ "M", sex == "female" ~
                                             "F", TRUE ~ NA)) |>
      dplyr::mutate(
        colony = dplyr::case_when(
          colony == "Hjelmsøya" ~ "Hjelmsoya",
          colony == "Hornøya" ~ "Hornoya",
          colony == "Røst" ~ "Rost",
          colony == "Runde and Ålesund" ~ "Runde",
          colony == "Bjørnøya" ~ "Bjornoya",
          TRUE ~ colony
        )
      ) |>
      dplyr::rename(dplyr::any_of(c(time_flight_or_colony_breeding = "time_at_colony"))) #BlKi cannot be distinguished as at a colony or in flight, so rename AtPu for consistency
  } #therefore ("time_flight_or_colony_breeding" & "AtPu") is actually "time_at_colony"
)) |>
  dplyr::mutate(
    dplyr::across(
      .cols = dplyr::contains("time"),
      .fns = ~ .x / daylength_hrs,
      .names = "std_{.col}"
    )
  ) |> #standardise each time column by the number of daylight hours
  dplyr::filter(dplyr::if_all(dplyr::contains("std"), ~ .x <= 1.0)) |> #standardisation shouldn't exceed 1
  tibble::remove_rownames()

##########################################################################################
#### Breeding Success ####
##########################################################################################

breeding_success_rost_files <- fs::dir_ls(path = "Data/Breeding success", regexp = "Rost") #Rost data is most update in separate file

# breeding_success_rost <- do.call("rbind", lapply(
#   breeding_success_rost_files,
#   FUN = function(file) {
#     file_info <- gsub("Data/Breeding success/|_BS|.xlsx|.xls|.csv", "", file)
#
#     read.csv(file, sep = ";") |>
#       janitor::clean_names() |>
#       dplyr::mutate(species = strsplit(file_info, "_")[[1]][2],
#                     colony =  strsplit(file_info, "_")[[1]][1]) |> #using file name, label colony and species
#       dplyr::rename(bs = breeding_success) |>
#       dplyr::select(-c(art, productivity_unit, se)) |>
#       dplyr::mutate(successes = NA) #populate missing column with NAs
#   }
# )) |>
#   tibble::remove_rownames()

breeding_success_rost <- do.call("rbind", lapply(
  breeding_success_rost_files,
  FUN = function(file) {
    file_info <- gsub("Data/Breeding success/|_BS|.xlsx|.xls|.csv", "", file)

    spp = strsplit(file_info, "_")[[1]][2]

    if(spp == "AtPu"){
      read.csv(file, sep = ";") |>
        janitor::clean_names() |>
        dplyr::mutate(species = spp,
                      colony =  strsplit(file_info, "_")[[1]][1]) |> #using file name, label colony and species
        dplyr::rename(bs = breeding_success) |>
        dplyr::select(-c(art, productivity_unit, se)) |>
        dplyr::mutate(successes = NA) #populate missing column with NAs
    }else if(spp == "BlKi"){
      read.csv(file) |>
        janitor::clean_names() |>
        dplyr::left_join(abundance_rost |>
                           dplyr::select(year, vedoy_contr, harbour_contr),by = "year") |>
        dplyr::rowwise() |> #rowwise necesary to calculate rowsums
        dplyr::mutate(vedoy_weight = vedoy_mean*vedoy_contr,
                      harbour_weight = harbour_mean*harbour_contr,
                      bs = vedoy_weight + harbour_weight) |>
        dplyr::ungroup() |>
        dplyr::mutate(species = spp,
                      colony =  strsplit(file_info, "_")[[1]][1]) |> #using file name, label colony and species
        dplyr::select(species, colony, year, bs) |>
        dplyr::mutate(successes = NA, n = NA) |>
        subset(year >= 1988 & year != 2025)
    }

  }
)) |>
  tibble::remove_rownames()

breeding_success <- read.csv("Data/Breeding success/Data_sst_SprSum_BS_ed_27022025.csv") |>
  janitor::clean_names() |>
  dplyr::mutate(
    species = dplyr::case_when(
      species == "Atlantic puffin" ~ "AtPu",
      species == "Black legged kittiwake" ~ "BlKi",
      TRUE ~ NA
    )
  ) |> #rename species to universal label
  dplyr::mutate(colony = dplyr::if_else(
    grepl("^Sklinna", colony),
    "Sklinna",
    dplyr::if_else(grepl("^Runde", colony), "Runde", colony)
  )) |> #remove unnecessary numbers from certain colonies' names
  dplyr::filter(colony != "Rost") |>
  dplyr::bind_rows(breeding_success_rost)

##########################################################################################
#### Morphology ####
##########################################################################################

morph_anda_files <- fs::dir_ls(path = "Data/Morpho/Anda") #list all data files

morphology_anda <- do.call("rbind", lapply(
  morph_anda_files,
  FUN = function(file) {
    lookup_vec <- c(weight = "body_mass_g",
                    scull = "head_bill_mm",
                    id = "ring")

    read.csv(file, sep = ";") |>
      janitor::clean_names() |>
      dplyr::rename(dplyr::any_of(lookup_vec)) |>
      dplyr::mutate(date = as.Date(date, tryFormats = c("%Y-%m-%d", "%Y/%m/%d", "%d.%m.%Y"))) |>
      dplyr::mutate(year = lubridate::year(date),
                    cdate_yday = as.numeric(format(date, "%j"))) |>
      #dplyr::mutate(cdate_yday = dplyr::if_else(is.na(cdate_yday), 187, cdate_yday)) |>
      {
        function(x) {
          #sex may not be present in the file so we need to add it
          if ("sex" %in% names(x)) {
            x
          } else{
            x |> dplyr::mutate(sex = NA)
          }
        }
      }() |>
      subset(!grepl("pull|Young?", age, ignore.case = TRUE)) |> #drop juveniles
      dplyr::mutate(dplyr::across(c(weight, scull), ~ as.numeric(.x))) |>
      dplyr::select(species, id, sex, year, cdate_yday, weight, scull) |> #select the relevant data
      dplyr::mutate(scull = dplyr::if_else(scull >= 120, scull / 10, scull)) |> #convert to mm
      tidyr::drop_na(year)
  }
)) |>
  dplyr::mutate(sex = dplyr::case_when(
    grepl("^male", sex, ignore.case = TRUE) ~ "M",
    grepl("^female", sex, ignore.case = TRUE) ~ "F",
    sex %in% c("M", "F") ~ sex,
    TRUE ~ NA
  )) |> #ensure sex is coded as "M"/"F"/NA
  subset(grepl("FRARC|RITRI", species, ignore.case = TRUE)) |>
  subset(scull >= 40 & weight >= 200) |> #drop assumed incorrectly input scull & weights
  dplyr::mutate(species = dplyr::if_else(grepl("FRARC", species, ignore.case = TRUE), "AtPu", "BlKi"),
                colony = "Anda") |>
  dplyr::mutate(year = dplyr::if_else(year == 1021, 2021, year)) |> #fix typo in year
  dplyr::mutate(dplyr::across(c(weight, scull), ~dplyr::if_else(.x == -1, NA, .x))) |> #assume -1 is placeholder for missing data
  # dplyr::group_by(species, id) |>
  # tidyr::fill(sex, .direction = "downup") |>
  # dplyr::ungroup() |>
  arrange(year, id) |>
  tibble::remove_rownames()

morph_files <- fs::dir_ls(path = "Data/Morpho/", type = "file") #list all data files

morphology <- do.call("rbind", lapply(
  #loop over data files and load in
  morph_files,
  FUN = function(file) {
    lookup_vec <- c(
      weight = "mass",
      weight = "body_mass",
      weight = "bird_weight",
      weight = "vekt",
      scull = "headbill",
      scull = "head_bill",
      scull = "avg_head_bill",
      scull = "head_bill_skull",
      scull = "hode_nebb",
      scull = "h_b",
      #(?)
      year = "yr",
      year = "ar",
      id = "ringnumber",
      id = "bird_id_ring_number",
      id = "ringnummer",
      id = "ring_no",
      id = "metal_ring",
      date = "cdate",
      date = "date_only",
      date = "dato",
      date = "measurement_catch_date",
      sex = "bird_id_sex"
    )

    file_info <- gsub("Data/Morpho/|_morpho|.xlsx|.csv", "", file)
    if (grepl(".*.xlsx$", file)) {
      morpho <- readxl::read_xlsx(file) |>
        janitor::clean_names() |>
        dplyr::rename(dplyr::any_of(lookup_vec)) |> #rename columns using `lookup_vec`
        dplyr::mutate(date = as.Date(
          date,
          tryFormats = c("%Y-%m-%d", "%Y/%m/%d", "%d.%m.%Y", "%d/%m/%Y")
        )) |> #convert odd date format to standard format
        dplyr::mutate(year = lubridate::year(date),
                      cdate_yday = as.numeric(format(date, "%j"))) #create julian day column
    } else if (grepl(".*.csv$", file)) {
      morpho <- read.csv(file)[, -1] |>
        janitor::clean_names() |>
        dplyr::rename(dplyr::any_of(lookup_vec)) |>
        dplyr::mutate(date = as.Date(date, tryFormats = c("%Y-%m-%d", "%Y/%m/%d", "%d.%m.%Y"))) |>
        {
          function(x) {
            #year may not be present in the file so we need to add it
            if ("year" %in% names(x)) {
              x
            } else{
              x |> dplyr::mutate(year = lubridate::year(date))
            }
          }
        }() |>
        dplyr::mutate(cdate_yday = as.numeric(format(date, "%j"))) |> #create julian day column
        dplyr::mutate(cdate_yday = dplyr::if_else(is.na(cdate_yday), 187, cdate_yday)) #misssing dates assumed to by 187 as midpoint of season
    }

    if (grepl("Hjelmsoya", file_info)) {
      sex <- readxl::read_xlsx(file, sheet = 2) |> #load sex info
        janitor::clean_names() |>
        dplyr::rename(dplyr::any_of(lookup_vec)) |>
        subset(norwegian_name %in% c("lunde", "Krykkje")) |> #standardise species names
        dplyr::mutate(species = dplyr::if_else(norwegian_name == "lunde", "AtPu", "BlKi")) |>
        dplyr::rename(fargekode = full_cc) #match identifier with morpho

      morpho <- morpho |>
        dplyr::mutate(species = dplyr::if_else(art == "Lunde", "AtPu", "BlKi")) |> #standardise species name
        dplyr::mutate(fargekode = gsub(":LB|:LBM|:RB", "", fargekode)) |> #remove identifier prefix
        dplyr::left_join(
          sex |>
            dplyr::select(species, id, sex),
          by = c("species", "id"),
          relationship = "many-to-many"
        ) |> #merge by id first
        dplyr::left_join(
          sex |>
            dplyr::select(species, fargekode, sex),
          by = c("species", "fargekode"),
          relationship = "many-to-many"
        ) |> #merge by fargekode second
        subset(age != "pull") |> #drop juveniles
        dplyr::mutate(sex = dplyr::if_else(!is.na(sex.x), sex.x, sex.y)) |> #fill sex column using sex.x and sex.y (assume agreement)
        dplyr::distinct() |> #drop possible duplications
        dplyr::mutate(scull = dplyr::if_else(scull %in% c(17.2, 17.3, 38.2, 49), NA, scull)) #input error where scull is identical to wing length
    }
    morpho |>
      dplyr::mutate(colony = strsplit(file_info, "_")[[1]][1]) |> #extract species and colony information from file path
      dplyr::mutate(species =  if (!grepl("Hjelmsoya", file_info)) {
        strsplit(file_info, "_")[[1]][2]
      } else{
        species
      }) |> #if not Hjelmsoya, use file name to populate species
      dplyr::mutate(id = as.numeric(gsub("\\D", "", id))) |> #remove non-numeric characters from id and convert to numeric
      dplyr::select(species, colony, id, sex, year, cdate_yday, weight, scull) |> #select the relevant data
      dplyr::mutate(dplyr::across(c(weight, scull), ~ ifelse(.x == -1, NA, .x))) |> #replace missing values coded as -1.00 with NAs
      tidyr::drop_na(year)
  }
)) |>
  #dplyr::mutate(scull = ifelse(scull >= 120, scull / 10, scull)) |> #convert to mm
  dplyr::mutate(scull = ifelse(scull <= 15, scull * 10, scull)) |> #convert from cm to mm
  dplyr::mutate(scull = dplyr::if_else(scull <= 30, NA, scull)) |> #assume massive sculls errors (?)
  dplyr::mutate(sex = dplyr::case_when(
    grepl("^male", sex, ignore.case = TRUE) ~ "M",
    grepl("^female", sex, ignore.case = TRUE) ~ "F",
    sex %in% c("M", "F") ~ sex,
    TRUE ~ NA
  )) |> #ensure sex is coded as "M"/"F"/NA
  tibble::remove_rownames() |>
  dplyr::bind_rows(morphology_anda) |>
  dplyr::mutate(dplyr::across(c(weight,scull), ~round(.x, digits = 2))) #Isfjorden has 8+ digits

phenology <- read.csv("Data/LookUp_Phenology.csv") |>
  janitor::clean_names() |> #convert colnames to lowercase and replace `.` with `_`
  dplyr::mutate(
    colony = dplyr::case_when(
      colony == "And" ~ "Anda",
      colony == "Hje" ~ "Hjelmsoya",
      colony == "Hor" ~ "Hornoya",
      colony == "Ros" ~ "Rost",
      colony == "Run" ~ "Runde",
      colony == "Bjo" ~ "Bjornoya",
      colony == "Isf" ~ "Isfjorden",
      colony == "Ale" ~ "Runde",
      colony == "Skl" ~ "Sklinna",
      TRUE ~ NA
    )
  ) #clean colony names to be consistent across dataframes

##########################################################################################
#### CMR ####
##########################################################################################

cmr_files <- fs::dir_ls(path = "Data/CMR/") #list all data files

cmr <- do.call("rbind", lapply(
  #loop over data files and load in
  cmr_files,
  FUN = function(file) {
    lookup_vec <- c(
      id = "ringnumber",
      id = "ring_number",
      id = "ringnummer",
      id = "bird_id_ring_number",
      id = "m_ring",
      id = "ring"
    )

    file_info <- gsub("Data/CMR/|_CMR|.xlsx|.xls|.csv", "", file)

    if (grepl(".*.xlsx$|.*.xls$", file)) {
      out <- readxl::read_excel(file) |>
        janitor::clean_names() |>
        dplyr::rename(dplyr::any_of(lookup_vec))  #rename columns using `lookup_vec`
    } else{
      out <- read.csv(file)[, -1] |>
        janitor::clean_names() |>
        dplyr::rename(dplyr::any_of(lookup_vec))
    }
    if (grepl("Hjelmsoya", file_info)) {
      # Hjelmsoya data contains juveniles (pull) which we ignore
      out <- subset(out, ringing_age != "pull")
    }

    out <- out |>
      dplyr::select(c(id, dplyr::matches("\\d"))) |> #select id and columns with numbers in its name
      dplyr::mutate(dplyr::across(dplyr::matches("\\d"), ~ ifelse(grepl("in Rørvik", .x), "0", .x))) |> #specific example in Sklinna where birds observed in different location (set as unobserved)
      dplyr::mutate(dplyr::across(dplyr::matches("\\d"), ~ gsub("\\D", "", .x))) |> #remove non-numeric characters from survival data
      tidyr::pivot_longer(-id, names_to = "year", values_to = "cmr") |> #convert to long format
      dplyr::mutate(year = as.numeric(gsub("\\D", "", year))) |>
      dplyr::mutate(year = ifelse(nchar(year) != 4, ifelse(year > 25, year +
                                                             1900, year + 2000), year)) |> #for Rost measurements, convert from two digit year (00, 91 etc) to four digit (2000,1991)
      dplyr::mutate(colony = strsplit(file_info, "_")[[1]][1],
                    species =  strsplit(file_info, "_")[[1]][2]) #extract species and colony information from file name

    if (!(grepl("^Anda", file_info) & grepl("AtPu$", file_info))) { #Anda puffins have double letter identifiers whilst all other colonies have numbers
      out <- out |>
        dplyr::mutate(id =  gsub("\\D", "", id)) |> #remove non-numeric characters from id
        dplyr::mutate(id = paste0(as.numeric(id) + seq(
          0, by = 0.5, length.out = dplyr::n()
        )),
        .by = c(year, id)) #where an id has been duplicated, add 0.5 to one of the entries to make unique id
      }
    out |>
      dplyr::mutate(cmr = ifelse(is.na(cmr), 0, cmr)) #replace missing values with 0 as assume unobserved

  }
)) |>
  dplyr::mutate(cmr = as.numeric(cmr)) |>
  dplyr::mutate(cmr = ifelse(cmr == 3, 1, cmr)) |> #(?)single entry of 3 in Sklinna BlKi is assumed to be data entry error
  #(?)assuming Rorvik observations invalid
  tidyr::drop_na(id) |>
  dplyr::filter(year < 2024) |> #drop 2024 year due to data ownership requirements
  tibble::remove_rownames()

