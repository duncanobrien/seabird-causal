##########################################################################################
#### Preamble ####
##########################################################################################

library(data.table)
data.table::setDTthreads(threads = 1)
library(magrittr)
library(lubridate)
library(suncalc)

arrival_dates <- readRDS("Data/Behaviour/BreedingSeasonStartEndDates.rds") %>%
  data.table::as.data.table() %>%
  subset(select = c(Species, Colony, ArrMean, DepMean)) %>%
  data.table::setnames(., c("species", "colony", "arrival_julian_mean","departure_julian_mean")) %>%
  .[, species := data.table::fifelse(species %in% "Fratercula_arctica", "AtPu", "BlKi")] %>% #rename species and colony for consistency
  .[,colony :=   data.table::fcase(
      colony %in% "Hjelmsoya","Hjelmsøya",
      colony %in% "Hornoya","Hornøya",
      colony %in% "Rost","Røst",
      colony %in% "Runde and Alesund","Runde and Ålesund",
      colony %in% "Bjornoya","Bjørnøya",
      default = colony)
  ] %>% #need to standardise colony names with other files
  .[, arrival_date_mean := as.Date(arrival_julian_mean, origin = "2024-12-31")] %>% #assume mean day is for a non-leapyear (2025 isn't a leap year) and that Jan 1st is day 1 (2024-12-31 is day 0)
  .[, `:=`(
    arrival_month_mean = lubridate::month(arrival_date_mean),
    arrival_day_mean = lubridate::day(arrival_date_mean)
  )] %>%
  .[, departure_date_mean := as.Date(departure_julian_mean, origin = "2024-12-31")] %>% #assume mean day is for a non-leapyear (2025 isn't a leap year) and that Jan 1st is day 1 (2024-12-31 is day 0)
  .[, `:=`(
    departure_month_mean = lubridate::month(departure_date_mean),
    departure_day_mean = lubridate::day(departure_date_mean)
  )]

BlKi_light <- readRDS("Data/Behaviour/kittiwake_light_data.RDS") %>% #kittiwake data
  data.table::as.data.table()
BlKi_wet <- readRDS("Data/Behaviour/kittiwake_immersion_data.RDS") %>% #kittiwake immersion data
  data.table::as.data.table() %>%
  merge(
    #all individuals present in AtPu_light
    subset(
      BlKi_light,
      select = c(
        colony,
        session_id,
        individ_id,
        date_time,
        year_tracked,
        std_light
      )
    ),
    by = c(
      "session_id",
      "date_time",
      "year_tracked",
      "individ_id",
      "colony"
    ),
    all.x = TRUE
  ) %>%
  merge(
    subset(
      arrival_dates,
      species %in% "BlKi",
      select = c(colony, arrival_day_mean, arrival_month_mean, departure_day_mean, departure_month_mean)
    ),
    by = c( "colony"),
    all.x = TRUE
  )
BlKi_colonies <- readRDS("Data/Behaviour/kittiwake_position_data.RDS") %>% #kittiwake colony coordinates
  #subset(select = c(colony, year_tracked, session_id, col_lon, col_lat)) %>%
  subset(select = c(colony, col_lon, col_lat)) %>%
  unique()

AtPu_light <- readRDS("Data/Behaviour/puffin_light_data.RDS") %>% #puffin data
  data.table::as.data.table()
AtPu_wet <- readRDS("Data/Behaviour/puffin_immersion_data.RDS") %>% #puffin immersion data
  data.table::as.data.table() %>%
  merge(
    #4 individuals not present in AtPu_light
    subset(
      AtPu_light,
      select = c(
        colony,
        session_id,
        individ_id,
        date_time,
        year_tracked,
        std_light
      )
    ),
    by = c(
      "session_id",
      "date_time",
      "year_tracked",
      "individ_id",
      "colony"
    ),
    all.x = TRUE
  ) %>%
  merge(
    subset(
      arrival_dates,
      species %in% "AtPu",
      select = c(colony, arrival_day_mean, arrival_month_mean, departure_day_mean, departure_month_mean)
    ),
    by = c("colony"),
    all.x = TRUE
  )
AtPu_colonies <- readRDS("Data/Behaviour/puffin_position_data.RDS") %>% #puffin colony coordinates
  #subset(select = c(colony, year_tracked, session_id, col_lon, col_lat)) %>%
  subset(select = c(colony, col_lon, col_lat)) %>%
  unique()

##########################################################################################
#### Process kittiwake data ####
##########################################################################################

# kittiwakes lay from late April (UK) to mid June (northern Norway), incubate for 27 days, then chicks fledge on average after 40 days. I have therefore included the period
# from mid-April to mid-August as the breeding season. Note kittiwakes will have returned to the colony before then (sometimes they event visit mid winter) but we can still classify this
# as non-breeding season I think.
# Classifying behaviour is harder than with puffins due to more foraging from the air and the lack of burrows (so we can't identify nest visits as darkness during the day). I use thresholds
# which are actually  similar to those for puffins from McKnight et al. 2011 MEPS. I have tested these with concurrent GPS data,
# and the match isn't too bad. For colony visits, I tested if using dry bouts with lower light levels during daytime would work, but sadly it didn't - most colony visits
# still have full light levels (birds not sitting, but standing on nest) so it is indistinguishable from sustained flight. There may be something to do in future using
# GPS data to help identify specific patterns but I do not have the time to do this. So I think you will just have to use dry time during breeding as a combination of flight
# and colony visits.

BlKi_wet <- BlKi_wet %>%
  .[, `:=`(date = as.Date(date_time),
           time = format(date_time, format = "%H:%M:%S"))] %>%
  .[, `:=`(
    year = lubridate::year(date),
    month = lubridate::month(date),
    day = lubridate::day(date)
  )] %>%
  # .[, season := data.table::fifelse(
  #   (month > 4 & month < 8) |
  #     (month == 4 & day >= 15) |
  #     (month == 8 & day <= 15),
  #   "breeding",
  #   "nonbreeding"
  # )] %>%
  .[, season := data.table::fifelse(
    (month > arrival_month_mean & month < departure_month_mean) |
      (month == arrival_month_mean & day >= arrival_day_mean) |
      (month == departure_month_mean & day <= departure_day_mean),
    "breeding",
    "nonbreeding"
  )] %>%
  .[, behaviour :=
      data.table::fcase(
        (std_light > 0 &
           std_conductivity > 0 & std_conductivity < 1),
        "foraging",
        # foraging = daylight and immersion >0% dry and > 0% wet - works all year
        (season %in% "nonbreeding" &
           std_light > 0 & std_conductivity == 0),
        "day_sustained_flight",
        # day sustained flight = daylight and immersion 100% dry - winter only
        (std_light > 0 & std_conductivity == 1),
        "day_rest_on_sea",
        # day resting on sea surface = daylight and immersion 100% wet - works all year
        (season %in% "nonbreeding" & std_light == 0),
        "night" # night time behaviour - non.breeding
      )] %>%
  merge(
    BlKi_colonies,
    by = c("colony"),
    all.x = TRUE,
    sort = FALSE
  )

BlKi_breeding_dates <- data.table::copy(BlKi_wet) %>%
  subset(season %in% "breeding",
         select = c("colony", "date", "col_lat", "col_lon")) %>%
  unique() %>% #find unique combinations of colony, day and coordinates
  data.table::setnames(c("col_lat", "col_lon"), c("lat", "lon")) %>% #rename day to date to match `getSunlightTimes` requirements
  .[, as.list(cbind(
    "colony" = colony,
    suncalc::getSunlightTimes(
      data = .,
      tz = "UTC",
      keep = c("sunrise", "sunset")
    )
  ))] #estimate sunrise and sunset times

BlKi_wet <- BlKi_wet %>%
  merge(
    subset(BlKi_breeding_dates, select = c(colony, date, sunrise, sunset)),
    by = c("colony", "date"),
    all.x = TRUE
  ) %>%
  .[, daylight :=
      data.table::fcase(
        #assign whether sampling time is during daylight hours
        (season %in% "breeding" &
           (
             is.na(sunrise) == TRUE |
               (date_time >= sunrise - 3600 &
                  date_time <= sunset + 3600) #(?)what about circumstances when std_light > 0
           )),
        "yes",
        (season %in% "nonbreeding" & std_light > 0),
        "yes",
        default = "no"
      )] %>%
  .[, behaviour := data.table::fcase(
    !is.na(behaviour),
    behaviour,
    (
      season %in% "breeding" &
        daylight %in% "yes" & std_conductivity %in% 0
    ),
    "breeding_daytime_flight_or_colony",
    # day sustained flight during breeding = full daylight and immersion 100% dry - could also be colony visits outside the burrow
    (season %in% "breeding" & daylight %in% "no"),
    "night"
  )] %>% # night time during breeding, now that colony visits are identified
  .[order(date), .SD, by = c("colony", "individ_id")]
# the rest of the data that wasn't allocated a behaviour (should be a small proportion only) can be discarded as it is unclear what the bird is doing (or light data is missing for example)

##########################################################################################
#### Summarise daily kittiwake data ####
##########################################################################################

BlKi_daily <- data.table::copy(BlKi_wet) %>%
  .[, .(
    daylength_hrs =  (10 / 60) * sum(daylight == "yes"),
    time_foraging_hrs = sum(behaviour == "foraging", na.rm = TRUE) * (10 /
                                                                        60),
    time_wet_daytime = sum(std_conductivity[daylight == "yes"]) * (10 /
                                                                     60),
    time_dry_daytime = sum(1 - std_conductivity[daylight == "yes"]) * (10 /
                                                                         60),
    time_flight_or_colony_breeding = sum(behaviour == "breeding_daytime_flight_or_colony", na.rm = TRUE) * (10 /
                                                                                                              60)
  ), by = c("colony",
            "individ_id",
            "latest_sex",
            "season",
            "date",
            "sunrise",
            "sunset")] %>%
  .[, daylength_hrs := replace(
    daylength_hrs,
    (
      season == "breeding" &
        is.na(sunrise) == FALSE & is.na(sunset) == FALSE
    ),
    na.omit(as.numeric(difftime(
      sunset, sunrise, units = "hours"
    )))
  )] %>%
  .[order(date), .SD, by = c("colony", "individ_id")]

saveRDS(BlKi_daily, "Data/Behaviour/OutputDat_Behav_BlKi.RDS")
saveRDS(BlKi_wet, "Data/Behaviour/OutputDat_Behav_BlKi_raw.RDS")

##########################################################################################
#### Process puffin data ####
##########################################################################################

# classify behaviour during non-breeding, from mid-August to mid-March (using method Fayet et al. 2017 Curr Biol), and during breeding, by identifying
# colony time with burrow visits during day time (method adapted from Fayet et al. 2017 MEPS). I'm ignoring night time burrow visits because I don't think that would be
# very relevant nor accurate as both sleeping on water and in burrow would have a similar signature when birds tuck their leg

AtPu_wet <- AtPu_wet %>%
  .[, `:=`(date = as.Date(date_time),
           time = format(date_time, format = "%H:%M:%S"))] %>%
  .[, `:=`(
    year = lubridate::year(date),
    month = lubridate::month(date),
    day = lubridate::day(date)
  )] %>%
  # .[, season := data.table::fifelse(
  #   (month > 3 & month < 8) |
  #     (month == 3 & day >= 15) |
  #     (month == 8 & day <= 15),
  #   "breeding",
  #   "nonbreeding"
  # )] %>%
  .[, season := data.table::fifelse(
    (month > arrival_month_mean & month < departure_month_mean) |
      (month == arrival_month_mean & day >= arrival_day_mean) |
      (month == departure_month_mean & day <= departure_day_mean),
    "breeding",
    "nonbreeding"
  )] %>%
  .[, behaviour :=
      data.table::fcase(
        (std_light > 0 & std_conductivity > 0.02 & std_conductivity < 0.98),
        "foraging",
        # foraging = daylight and immersion >2% dry and > 2% wet - works all year
        (season %in% "nonbreeding" &
           std_light > 0 & std_conductivity <= 0.02) ,
        "day_sustained_flight",
        # day sustained flight = daylight and immersion >=98% dry - winter only
        (std_light > 0 & std_conductivity >= 0.98) ,
        "day_rest_on_sea",
        # day resting on sea surface = daylight and immersion >=98% wet - works all year
        (season %in% "nonbreeding" & std_light == 0) ,
        "night" # night time behaviour: because of leg tucking it's hard to differentiate, so we just say night - winter only
      )] %>%
  merge(
    AtPu_colonies,
    by = c("colony"),
    all.x = TRUE,
    sort = FALSE
  )

AtPu_breeding_dates <- data.table::copy(AtPu_wet) %>%
  subset(season %in% "breeding",
         select = c("colony", "date", "col_lat", "col_lon")) %>%
  unique() %>% #find unique combinations of colony, day and coordinates
  data.table::setnames(c("col_lat", "col_lon"), c("lat", "lon")) %>% #rename day to date to match `getSunlightTimes` requirements
  .[, as.list(cbind(
    "colony" = colony,
    suncalc::getSunlightTimes(
      data = .,
      tz = "UTC",
      keep = c("sunrise", "sunset")
    )
  ))] #estimate sunrise and sunset times

AtPu_wet <- AtPu_wet %>%
  merge(
    subset(AtPu_breeding_dates, select = c(colony, date, sunrise, sunset)),
    by = c("colony", "date"),
    all.x = TRUE
  ) %>%
  .[, daylight :=
      data.table::fcase(
        #assign whether sampling time is during daylight hours
        (season %in% "breeding" &
           (
             is.na(sunrise) == TRUE |
               (date_time >= sunrise - 3600 &
                  date_time <= sunset + 3600) #(?)what about circumstances when std_light > 0
           )),
        "yes",
        (season %in% "nonbreeding" & std_light > 0),
        "yes",
        default = "no"
      )] %>%
  .[, burrow1 :=
      data.table::fifelse(
        #assign as in a burrow if underground during breeding season
        (
          season %in% "breeding" &
            daylight %in% "yes" &
            std_light < 1 &
            std_conductivity < 0.25
        ),
        "in_burrow",
        NA
      )] %>%
  .[, burrow2 :=
      data.table::fifelse(burrow1 %in% "in_burrow" &
                            #if bird is currently in a burrow
                            (
                              (
                                data.table::shift(session_id, n = 1, type = "lag") %in% session_id &
                                  data.table::shift(burrow1, n = 1, type = "lag") %in% "in_burrow" #%in% required over == due to presence of NAs
                              ) |
                                #and that bird was in a burrow at the previous sample time

                                (
                                  data.table::shift(session_id, n = 1, type = "lead") %in% session_id &
                                    data.table::shift(burrow1, n = 1, type = "lead") %in% "in_burrow"
                                ) #or is in a burrow at the next sample time
                            ), "colony", #assign to being at the 'colony'
                          NA), by = c("individ_id")] %>%
  .[, behaviour := ifelse(burrow2 %in% "colony", "at_colony", behaviour)] %>%
  .[, `:=`(burrow1 = NULL, burrow2 = NULL)] %>% #drop now redundant columns
  .[, behaviour := ifelse((
    season %in% "breeding" &
      daylight %in% "no" &
      is.na(behaviour) == TRUE
  ),
  "night",
  behaviour)] %>% # night time during breeding, now that colony visits are identified
  .[order(date), .SD, by = c("colony", "individ_id")] # the rest of the data that wasn't allocated a behaviour (should be a small proportion only) can be discarded as it is unclear what the bird is doing (or light data is missing for example)

##########################################################################################
#### Summarise daily puffin data ####
##########################################################################################

AtPu_daily <- data.table::copy(AtPu_wet) %>%
  .[, .(
    daylength_hrs =  (10 / 60) * sum(daylight == "yes"),
    time_foraging_hrs = sum(behaviour == "foraging", na.rm = TRUE) * (10 /
                                                                        60),
    time_wet_daytime = sum(std_conductivity[daylight == "yes"]) * (10 /
                                                                     60),
    time_dry_daytime = sum(1 - std_conductivity[daylight == "yes"]) * (10 /
                                                                         60),
    time_at_colony = sum(behaviour == "at_colony", na.rm = TRUE) * (10 /
                                                                      60)
  ), by = c("colony",
            "individ_id",
            "latest_sex",
            "season",
            "date",
            "sunrise",
            "sunset")] %>%
  .[, daylength_hrs := replace(
    daylength_hrs,
    (
      season == "breeding" &
        is.na(sunrise) == FALSE & is.na(sunset) == FALSE
    ),
    na.omit(as.numeric(difftime(
      sunset, sunrise, units = "hours"
    )))
  )] %>%
  .[order(date), .SD, by = c("colony", "individ_id")]

saveRDS(AtPu_daily, "Data/Behaviour/OutputDat_Behav_AtPu.RDS")
saveRDS(AtPu_wet, "Data/Behaviour/OutputDat_Behav_AtPu_raw.RDS")
