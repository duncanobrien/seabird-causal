##########################################################################################
#### Preamble ####
##########################################################################################

library(pbmcapply)
library(foreach)
library(dplyr)
library(purrr)
library(brms)
library(ordbetareg)
library(future)

set.seed(333)

source("Code/I_clean_data.R")
source("Code/utilities/marg_effect_fn.R")
source("Code/utilities/marg_curve_fn.R")

multiple_diag <- function(model_ls, n_sims) { #function for extracts diagnostics from multiple models
  preds <- "^b.*|^sd.*|sigma|^Intercept$|phi"

  lapply(seq_along(model_ls), function(x) {
    rhats <- brms::rhat(model_ls[[x]])
    data.frame(
      "species" = sub("\\ .*", "", unique(model_ls[[x]]$data$pop_id)[1]),
      "response" = as.character(model_ls[[x]]$formula$resp),
      "predictor" = grep(preds, brms::variables(model_ls[[x]]), value = TRUE),
      "lag" = x - 1,
      "rhat" = rhats[grepl(preds, names(rhats))],
      "divergences" = rstan::get_num_divergent(model_ls[[x]]$fit),
      "treedepth" = rstan::get_num_max_treedepth(model_ls[[x]]$fit),
      "ebfmi" = sum(rstan::get_bfmi(model_ls[[x]]$fit) < 0.3)
    ) |>
      dplyr::mutate(mc_sim = x)
  }) |>
    do.call("rbind", args = _) |>
    tibble::remove_rownames()
}

timeline_data <- readRDS("Data/fused_timeline_data.RDS")

sst_yr <- read.csv("Data/SST/OutputDat_mean_SST.csv") |>
  dplyr::select(species,colony,season,year,mean_sst) |>
  dplyr::mutate(season = dplyr::if_else(season == "breeding","br","nbr")) |>
  tidyr::pivot_wider(names_from = season,values_from = mean_sst,names_prefix = "mean_sst_")

precip_yr <- read.csv("Data/Precipitation/OutputDat_mean_precip.csv") |>
  subset(season == "breeding") #subset to breeding as birds only impacted by local conditions during this season

airtemp_yr <- read.csv("Data/TAS/OutputDat_mean_airtemp.csv") |>
  dplyr::mutate(season = dplyr::if_else(season == "breeding","br","nbr")) |>
  tidyr::pivot_wider(names_from = season,values_from = mean_airtemp,names_prefix = "mean_airtemp_")

storm_yr <- read.csv("Data/Storm/storms25_6_krykkje_allcolonies.csv", sep = ";") |>
  rbind( read.csv("Data/Storm/storms25_6_lunde_allcolonies.csv")[,-1]) |>
  janitor::clean_names() |>
  dplyr::mutate(
    species = dplyr::case_when(
      species == "Puffin" ~ "AtPu",
      species == "Kittiwake" ~ "BlKi",
      TRUE ~ NA
    )
  )  |> #rename species to universal label
  dplyr::mutate(year = year + 1) |> #as storms are estimated in Nov-December, technically they are associated with the following year's breeding season
  dplyr::select(species, colony, year, tot_duration)

wind_yr <- read.csv("Data/Wind/OutputDat_mean_wind.csv") |>
  dplyr::select(species,colony,season,year,mean_wind) |>
  dplyr::mutate(season = dplyr::if_else(season == "breeding","br","nbr")) |>
  tidyr::pivot_wider(names_from = season,values_from = mean_wind,names_prefix = "mean_wind_")

fish_catch <- read.csv("Data/Fishery/OutputDat_TotCatch.csv") |>
  dplyr::reframe(std_catch = sum(std_catch), .by = c(species, colony, year, season)) |> #sum all fish species catches as assumed equally important
  subset(season == "breeding")

##########################################################################################
#### Prepare data ####
##########################################################################################

dag_data <- pbmcapply::pbmclapply(seq_along(timeline_data), function(timeline) {
  lapply(seq_along(timeline_data[[timeline]]), function(x) {
    timeline_data[[timeline]][[x]] |>
      dplyr::mutate(pop_id = names(timeline_data)[timeline]) |>
      tidyr::separate_wider_delim(
        pop_id,
        delim = " ",
        names = c("species", "colony"),
        cols_remove = FALSE
      ) |>
      dplyr::right_join(sst_yr |>
                          dplyr::mutate(pop_id = paste(species,colony)) |>
                          subset(pop_id == names(timeline_data)[timeline]),
                        by = c("species", "colony", "pop_id", "year")) |> #full join of environmenntal so we don't lose response data due to lagging process
      dplyr::left_join(precip_yr, by = c("species", "colony", "year")) |>
      dplyr::left_join(airtemp_yr, by = c("species", "colony", "year")) |>
      dplyr::left_join(storm_yr, by = c("species", "colony", "year")) |>
      dplyr::left_join(wind_yr, by = c("species", "colony", "year")) |>
      dplyr::left_join(fish_catch, by = c("species", "colony", "year", "season")) |>
      dplyr::left_join(abundances |>
                         dplyr::select(-tot_count), by = c("species", "colony", "year")) |> #merge explanatory variables and abundances (to extract sampling effort)
      dplyr::mutate(breeding_success = ifelse(species %in% "BlKi", breeding_success /
                                                2, breeding_success)) |>
      dplyr::group_by(species, colony) |>
      dplyr::arrange(year,.by_group = TRUE) |>
      tidyr::fill(nsites, .direction = "updown") |>
      dplyr::ungroup() |>
      dplyr::mutate(mc_sim = x)

  }) |>
    do.call("rbind", args = _) |>
    dplyr::group_by(pop_id, mc_sim) |>
    dplyr::arrange(year, .by_group = TRUE) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      dplyr::across(
        c(behaviour:abundance, mean_sst_br:std_catch),
        ~ dplyr::lag(.x, n = 1),
        .names = "{.col}_lag1"
      ),
      dplyr::across(
        c(behaviour:abundance, mean_sst_br:std_catch),
        ~ dplyr::lag(.x, n = 2),
        .names = "{.col}_lag2"
      ),
      dplyr::across(
        c(behaviour:abundance, mean_sst_br:std_catch),
        ~ dplyr::lag(.x, n = 3),
        .names = "{.col}_lag3"
      ),
      dplyr::across(
        c(behaviour:abundance, mean_sst_br:std_catch),
        ~ dplyr::lag(.x, n = 4),
        .names = "{.col}_lag4"
      ),
      dplyr::across(
        c(behaviour:abundance, mean_sst_br:std_catch),
        ~ dplyr::lag(.x, n = 5),
        .names = "{.col}_lag5"
      ),
      dplyr::across(
        c(behaviour:abundance, mean_sst_br:std_catch),
        ~ dplyr::lag(.x, n = 6),
        .names = "{.col}_lag6"
      ),
      dplyr::across(
        c(behaviour:abundance, mean_sst_br:std_catch),
        ~ dplyr::lag(.x, n = 7),
        .names = "{.col}_lag7"
      ),
      .by = c(pop_id, mc_sim)
    )
}, mc.cores = 3) |>
  do.call("rbind", args = _) |>
  dplyr::mutate(pop_id_year = factor(paste(pop_id, year, sep = "_")),
                pop_mc_sim = factor(paste(pop_id, mc_sim, sep = "_"))) |>
  subset(mc_sim %in% 1:1000)

# dag_data <- pbmcapply::pbmclapply(seq_along(timeline_data), function(timeline) {
#   lapply(seq_along(timeline_data[[timeline]]), function(x) {
#     timeline_data[[timeline]][[x]] |>
#       dplyr::mutate(pop_id = names(timeline_data)[timeline]) |>
#       tidyr::separate_wider_delim(
#         pop_id,
#         delim = " ",
#         names = c("species", "colony"),
#         cols_remove = FALSE
#       ) |>
#       dplyr::left_join(sst_yr, by = c("species", "colony", "year")) |>
#       dplyr::left_join(precip_yr, by = c("species", "colony", "year")) |>
#       dplyr::left_join(airtemp_yr, by = c("species", "colony", "year")) |>
#       dplyr::left_join(storm_yr, by = c("species", "colony", "year")) |>
#       dplyr::left_join(wind_yr, by = c("species", "colony", "year")) |>
#       dplyr::left_join(fish_catch, by = c("species", "colony", "year", "season")) |>
#       dplyr::left_join(abundances |>
#                          dplyr::select(-tot_count), by = c("species", "colony", "year")) |> #merge explanatory variables and abundances (to extract sampling effort)
#       dplyr::mutate(breeding_success = ifelse(species %in% "BlKi", breeding_success /
#                                                 2, breeding_success)) |>
#       dplyr::group_by(species, colony) |>
#       tidyr::fill(nsites, .direction = "down") |>
#       dplyr::ungroup() |>
#       dplyr::mutate(mc_sim = x)
#   }) |>
#     do.call("rbind", args = _) |>
#     dplyr::group_by(pop_id, mc_sim) |>
#     dplyr::arrange(year, .by_group = TRUE) |>
#     dplyr::ungroup() |>
#     dplyr::mutate(
#       dplyr::across(
#         c(behaviour:abundance, mean_sst_br:std_catch),
#         ~ dplyr::lag(.x, n = 1),
#         .names = "{.col}_lag1"
#       ),
#       dplyr::across(
#         c(behaviour:abundance, mean_sst_br:std_catch),
#         ~ dplyr::lag(.x, n = 2),
#         .names = "{.col}_lag2"
#       ),
#       dplyr::across(
#         c(behaviour:abundance, mean_sst_br:std_catch),
#         ~ dplyr::lag(.x, n = 3),
#         .names = "{.col}_lag3"
#       ),
#       dplyr::across(
#         c(behaviour:abundance, mean_sst_br:std_catch),
#         ~ dplyr::lag(.x, n = 4),
#         .names = "{.col}_lag4"
#       ),
#       dplyr::across(
#         c(behaviour:abundance, mean_sst_br:std_catch),
#         ~ dplyr::lag(.x, n = 5),
#         .names = "{.col}_lag5"
#       ),
#       dplyr::across(
#         c(behaviour:abundance, mean_sst_br:std_catch),
#         ~ dplyr::lag(.x, n = 6),
#         .names = "{.col}_lag6"
#       ),
#       dplyr::across(
#         c(behaviour:abundance, mean_sst_br:std_catch),
#         ~ dplyr::lag(.x, n = 7),
#         .names = "{.col}_lag7"
#       ),
#       .by = c(pop_id, mc_sim)
#     )
# }, mc.cores = 3) |>
#   do.call("rbind", args = _) |>
#   dplyr::mutate(pop_id_year = factor(paste(pop_id, year, sep = "_")),
#                 pop_mc_sim = factor(paste(pop_id, mc_sim, sep = "_"))) |>
#   subset(mc_sim %in% 1:1000)

##########################################################################################
#### SST influence abundance ####
##########################################################################################

abun_sst_atpu <- lapply(0:6, function(l) {

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(
      year,
      abundance,
      mean_sst_br,
      paste0("mean_sst_br_lag", 1:6),
      mean_airtemp_br,
      paste0("mean_airtemp_br_lag", 1:6),
      total_precipitation,
      paste0("total_precipitation_lag", 1:6),
      mean_wind_br,
      paste0("mean_wind_br_lag", 1:6),
      pop_id,
      pop_id_year,
      mc_sim,
      nsites,
      colony,
      species
    ) |>
    dplyr::mutate(abundance = log(abundance)) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(
      paste0(
        "abundance ~ pop_id + mean_sst_br + mean_airtemp_br + total_precipitation + mean_wind_br + offset(log(nsites))"
      )
    )

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(
        c(
          mean_sst_br,
          mean_airtemp_br,
          total_precipitation,
          mean_wind_br
        ),
        ~ mean(.x, na.rm = TRUE)
      )) #save covariate means to untransform

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(
        c(
          mean_sst_br,
          mean_airtemp_br,
          total_precipitation,
          mean_wind_br
        ),
        ~ sd(.x, na.rm = TRUE)
      )) #save covariate sds to untransform

  } else{
    bform <- as.formula(
      paste0(
        "abundance ~ pop_id  + mean_sst_br_lag",
        l
        ,
        "+ mean_airtemp_br_lag",
        l
        ,
        "+ total_precipitation_lag",
        l
        ,
        "+ mean_wind_br_lag",
        l
        ,
        "+ offset(log(nsites))"
      )
    )

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(
        c(
          "mean_sst_br",
          "mean_airtemp_br",
          "total_precipitation",
          "mean_wind_br"
        ),
        "_lag",
        l
      ), ~ mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(
        c(
          "mean_sst_br",
          "mean_airtemp_br",
          "total_precipitation",
          "mean_wind_br"
        ),
        "_lag",
        l
      ), ~ sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  )))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  )))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("total_precipitation"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  )))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  ))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 3), class = "b"),
        prior(normal(0, 3), class = "Intercept"),
        prior(exponential(1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i) #estimate marginal effect (the average treatment effect)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i) #estimate marginal curves (across the range of driver)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)}) #try to estimate approximate leave-one-out cross validation

    if(is.character(ll)){ #if warning, estimate exact leave-one-out cross validation (reloo)
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log() #estimate average LOO across all simulation models

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l) #extract diagnostics across all simulation models

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l) #extract prior sensitivities across all simulation models

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l) #extract marginal effects across all simulation models

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l) #extract marginal curves across all simulation models

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(abun_sst_atpu,file = "Results/models/abun_sst_atpu.RDS")

abun_sst_blki <- lapply(0:4, function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(
      year,
      abundance,
      mean_sst_br,
      paste0("mean_sst_br_lag", 1:4),
      mean_airtemp_br,
      paste0("mean_airtemp_br_lag", 1:4),
      total_precipitation,
      paste0("total_precipitation_lag", 1:4),
      mean_wind_br,
      paste0("mean_wind_br_lag", 1:4),
      pop_id,
      pop_id_year,
      mc_sim,
      nsites,
      colony,
      species
    ) |>
    dplyr::mutate(abundance = log(abundance)) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(
      paste0(
        "abundance ~ pop_id + mean_sst_br + mean_airtemp_br + total_precipitation + mean_wind_br + offset(log(nsites))"
      )
    )

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(
        c(
          mean_sst_br,
          mean_airtemp_br,
          total_precipitation,
          mean_wind_br
        ),
        ~ mean(.x, na.rm = TRUE)
      ))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(
        c(
          mean_sst_br,
          mean_airtemp_br,
          total_precipitation,
          mean_wind_br
        ),
        ~ sd(.x, na.rm = TRUE)
      ))

  } else{
    bform <- as.formula(
      paste0(
        "abundance ~ pop_id  + mean_sst_br_lag",
        l
        ,
        "+ mean_airtemp_br_lag",
        l
        ,
        "+ total_precipitation_lag",
        l
        ,
        "+ mean_wind_br_lag",
        l
        ,
        "+ offset(log(nsites))"
      )
    )

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(
        c(
          "mean_sst_br",
          "mean_airtemp_br",
          "total_precipitation",
          "mean_wind_br"
        ),
        "_lag",
        l
      ), ~ mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(
        c(
          "mean_sst_br",
          "mean_airtemp_br",
          "total_precipitation",
          "mean_wind_br"
        ),
        "_lag",
        l
      ), ~ sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  )))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  )))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("total_precipitation"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  )))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~
                                  c(scale(
                                    .x, center = TRUE, scale = TRUE
                                  ))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 3), class = "b"),
        prior(normal(0, 3), class = "Intercept"),
        prior(exponential(1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  future::plan(sequential)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(abun_sst_blki,file = "Results/models/abun_sst_blki.RDS")

##########################################################################################
#### Storm influence abundance ####
##########################################################################################

abun_storm_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  abundance,
                  tot_duration,
                  paste0("tot_duration_lag", 1:6),
                  mean_sst_nbr,
                  paste0("mean_sst_nbr_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  nsites,
                  colony,
                  species) |>
    dplyr::mutate(abundance = log(abundance)) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("abundance ~ pop_id + tot_duration + mean_sst_nbr  + offset(log(nsites))"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(tot_duration, mean_sst_nbr), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(tot_duration, mean_sst_nbr), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "abundance ~ pop_id  + tot_duration_lag",
      l
      ,"+ mean_sst_nbr_lag",
      l
      ," + offset(log(nsites))"
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data  |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("tot_duration"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_nbr"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 2), class = "b"),
        prior(normal(0, 3), class = "Intercept"),
        prior(exponential(1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(abun_storm_atpu,file = "Results/models/abun_storm_atpu.RDS")

abun_storm_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  abundance,
                  tot_duration,
                  paste0("tot_duration_lag", 1:4),
                  mean_sst_nbr,
                  paste0("mean_sst_nbr_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  nsites,
                  colony,
                  species) |>
    dplyr::mutate(abundance = log(abundance)) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("abundance ~ pop_id + tot_duration + mean_sst_nbr  + offset(log(nsites))"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(tot_duration, mean_sst_nbr), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(tot_duration, mean_sst_nbr), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "abundance ~ pop_id  + tot_duration_lag",
      l
      ,"+ mean_sst_nbr_lag",
      l
      ," + offset(log(nsites))"
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("tot_duration"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_nbr"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 2), class = "b"),
        prior(normal(0, 3), class = "Intercept"),
        prior(exponential(1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(abun_storm_blki,file = "Results/models/abun_storm_blki.RDS")

##########################################################################################
#### Fishing influence abundance ####
##########################################################################################

abun_fish_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  abundance,
                  std_catch,
                  paste0("std_catch_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  nsites,
                  colony,
                  species) |>
    dplyr::mutate(abundance = log(abundance)) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~log1p(.x))) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("abundance ~ pop_id + std_catch + offset(log(nsites))"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "abundance ~ pop_id  + std_catch_lag",
      l
      ,"+ offset(log(nsites))"
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 3), class = "b"),
        prior(normal(0, 3), class = "Intercept"),
        prior(exponential(1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(abun_fish_atpu,file = "Results/models/abun_fish_atpu.RDS")

abun_fish_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  abundance,
                  std_catch,
                  paste0("std_catch_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  nsites,
                  colony,
                  species) |>
    dplyr::mutate(abundance = log(abundance)) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~log1p(.x))) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("abundance ~ pop_id + std_catch + offset(log(nsites))"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "abundance ~ pop_id  + std_catch_lag",
      l
      ,"+ offset(log(nsites))"
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 1, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 2), class = "b"),
        prior(normal(0, 3), class = "Intercept"),
        prior(exponential(1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(abun_fish_blki,file = "Results/models/abun_fish_blki.RDS")

##########################################################################################
#### SST influence survival ####
##########################################################################################

surv_sst_atpu <- lapply(1:7, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  mc_sim,
                  survival,
                  paste0("mean_airtemp_br_lag", 1:7),
                  paste0("mean_sst_br_lag", 1:7),
                  paste0("mean_wind_br_lag", 1:7),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  bform <- as.formula(paste0(
    "survival ~ pop_id  + mean_sst_br_lag",
    l
    ,"+ mean_airtemp_br_lag",
    l
    ,"+ mean_wind_br_lag",
    l
  ))

  pred_mean <- dag_data |>
    dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br","mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

  pred_sd <- dag_data |>
    dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br","mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {

    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod), warning = function(w){conditionMessage(w)})

    if(is.character(ll)){
      ll <- suppressMessages(loo(mod, reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l - 1)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(surv_sst_atpu,file = "Results/models/surv_sst_atpu.RDS")

surv_sst_blki <- lapply(1:5,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  mc_sim,
                  survival,
                  mean_airtemp_br,
                  paste0("mean_airtemp_br_lag", 1:5),
                  mean_sst_br,
                  paste0("mean_sst_br_lag", 1:5),
                  mean_wind_br,
                  paste0("mean_wind_br_lag", 1:5),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  if(l == 0){
    bform <- as.formula(paste0(
      "survival ~ pop_id  + mean_sst_br + mean_airtemp_br + mean_wind_br"
    ))

    pred_mean <- dag_data |>
      dplyr::reframe(dplyr::across(c("mean_sst_br","mean_airtemp_br","mean_wind_br"), ~mean(.x, na.rm = TRUE)))

    pred_sd <- dag_data |>
      dplyr::reframe(dplyr::across(c("mean_sst_br","mean_airtemp_br","mean_wind_br"), ~sd(.x, na.rm = TRUE)))
  }else{
    bform <- as.formula(paste0(
      "survival ~ pop_id  + mean_sst_br_lag",
      l
      ,"+ mean_airtemp_br_lag",
      l
      ,"+ mean_wind_br_lag",
      l
    ))

    pred_mean <- dag_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br","mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- dag_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br","mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data  |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l - 1)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(surv_sst_blki,file = "Results/models/surv_sst_blki.RDS")

##########################################################################################
#### Storm influence survival ####
##########################################################################################

surv_storm_atpu <- lapply(1:7, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  survival,
                  paste0("tot_duration_lag", 1:7),
                  paste0("mean_sst_nbr_lag", 1:7),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  nsites,
                  colony,
                  species) |>
    na.omit()

  bform <- as.formula(paste0(
    "survival ~ pop_id  + tot_duration_lag",
    l
    ,"+ mean_sst_nbr_lag",
    l
  ))

  pred_mean <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~mean(.x, na.rm = TRUE)))

  pred_sd <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("tot_duration"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_nbr"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l - 1)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(surv_storm_atpu,file = "Results/models/surv_storm_atpu.RDS")

surv_storm_blki <- lapply(1:5, function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  survival,
                  paste0("tot_duration_lag", 1:5),
                  paste0("mean_sst_nbr_lag", 1:5),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  nsites,
                  colony,
                  species) |>
    na.omit()

  bform <- as.formula(paste0(
    "survival ~ pop_id  + tot_duration_lag",
    l
    ,"+ mean_sst_nbr_lag",
    l
  ))

  pred_mean <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~mean(.x, na.rm = TRUE)))

  pred_sd <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("tot_duration", "mean_sst_nbr"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("tot_duration"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_nbr"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l - 1)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(surv_storm_blki,file = "Results/models/surv_storm_blki.RDS")

##########################################################################################
#### Fishing influence survival ####
##########################################################################################

surv_fish_atpu <- lapply(1:7, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  mc_sim,
                  survival,
                  paste0("std_catch_lag", 1:7),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x)))|>
    na.omit()

  bform <- as.formula(paste0(
    "survival ~ pop_id  + std_catch_lag",
    l
  ))

  pred_mean <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

  pred_sd <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  mod_data <- mod_data  |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.975, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l - 1)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(surv_fish_atpu,file = "Results/models/surv_fish_atpu.RDS")

surv_fish_blki <- lapply(1:5, function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  mc_sim,
                  survival,
                  paste0("std_catch_lag", 1:5),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x)))|>
    na.omit()

  bform <- as.formula(paste0(
    "survival ~ pop_id  + std_catch_lag",
    l
  ))

  pred_mean <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

  pred_sd <- mod_data |>
    dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.975, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l - 1)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l - 1)

  return(
    list( "pred_mean" = pred_mean,
          "pred_sd" = pred_sd,
          "looic" = elpd_pointwise,
          "marg_effect" = marg_effect,
          "marg_curves" = marg_curves,
          "diagnostics" = diags,
          "prior_sens" = prior_sens
    ))

})

saveRDS(surv_fish_blki,file = "Results/models/surv_fish_blki.RDS")

##########################################################################################
#### SST influence breeding success ####
##########################################################################################

bs_sst_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  breeding_success,
                  mean_airtemp_br,
                  paste0("mean_airtemp_br_lag", 1:6),
                  mean_sst_br,
                  paste0("mean_sst_br_lag", 1:6),
                  total_precipitation,
                  paste0("total_precipitation_lag", 1:6),
                  mean_wind_br,
                  paste0("mean_wind_br_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("breeding_success ~ pop_id + mean_sst_br + mean_airtemp_br + total_precipitation + mean_wind_br"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, total_precipitation, mean_wind_br), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, total_precipitation, mean_wind_br), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "breeding_success ~ pop_id + mean_sst_br_lag",
      l
      ,"+ mean_airtemp_br_lag",
      l
      , "+ total_precipitation_lag",
      l
      ,"+ mean_wind_br_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "total_precipitation", "mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "total_precipitation", "mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("total_precipitation"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(bs_sst_atpu,file = "Results/models/bs_sst_atpu.RDS")

bs_sst_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  breeding_success,
                  mean_airtemp_br,
                  paste0("mean_airtemp_br_lag", 1:4),
                  mean_sst_br,
                  paste0("mean_sst_br_lag", 1:4),
                  total_precipitation,
                  paste0("total_precipitation_lag", 1:4),
                  mean_wind_br,
                  paste0("mean_wind_br_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("breeding_success ~ pop_id + mean_sst_br + mean_airtemp_br + total_precipitation + mean_wind_br"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, total_precipitation, mean_wind_br), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, total_precipitation, mean_wind_br), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "breeding_success ~ pop_id + mean_sst_br_lag",
      l
      ,"+ mean_airtemp_br_lag",
      l
      , "+ total_precipitation_lag",
      l
      ,"+ mean_wind_br_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "total_precipitation", "mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "total_precipitation", "mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("total_precipitation"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(bs_sst_blki,file = "Results/models/bs_sst_blki.RDS")

##########################################################################################
#### Fishing influence breeding success ####
##########################################################################################

bs_fish_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  breeding_success,
                  std_catch,
                  paste0("std_catch_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x))) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("breeding_success ~ pop_id + std_catch"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "breeding_success ~ pop_id  + std_catch_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data  |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(bs_fish_atpu,file = "Results/models/bs_fish_atpu.RDS")

bs_fish_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  breeding_success,
                  std_catch,
                  paste0("std_catch_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x))) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("breeding_success ~ pop_id + std_catch"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "breeding_success ~ pop_id  + std_catch_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(bs_fish_blki,file = "Results/models/bs_fish_blki.RDS")

##########################################################################################
#### SST influence morphology ####
##########################################################################################

morph_sst_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  morphology,
                  mean_sst_br,
                  paste0("mean_sst_br_lag", 1:6),
                  mean_airtemp_br,
                  paste0("mean_airtemp_br_lag", 1:6),
                  mean_wind_br,
                  paste0("mean_wind_br_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("morphology ~ pop_id + mean_sst_br + mean_airtemp_br + mean_wind_br"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, mean_wind_br), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, mean_wind_br), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "morphology ~ pop_id  + mean_sst_br_lag",
      l
      ,"+ mean_airtemp_br_lag",
      l
      ,"+ mean_wind_br_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data  |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 50), class = "b")
        # ,prior(normal(0, 10), coef = "pop_idAtPuHjelmsoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuHornoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuRost"),
        # prior(normal(0, 10),  coef = "pop_idAtPuRunde")
        ,prior(normal(400, 25), class = "Intercept")
        ,prior(exponential(0.1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(morph_sst_atpu,file = "Results/models/morph_sst_atpu.RDS")

morph_sst_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  morphology,
                  mean_sst_br,
                  paste0("mean_sst_br_lag", 1:4),
                  mean_airtemp_br,
                  paste0("mean_airtemp_br_lag", 1:4),
                  mean_wind_br,
                  paste0("mean_wind_br_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("morphology ~ pop_id + mean_sst_br + mean_airtemp_br + mean_wind_br"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, mean_wind_br), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br, mean_airtemp_br, mean_wind_br), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "morphology ~ pop_id  + mean_sst_br_lag",
      l
      ,"+ mean_airtemp_br_lag",
      l
      ,"+ mean_wind_br_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_airtemp_br", "mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_airtemp_br"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 50), class = "b")
        # ,prior(normal(0, 10), coef = "pop_idAtPuHjelmsoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuHornoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuRost"),
        # prior(normal(0, 10),  coef = "pop_idAtPuRunde")
        ,prior(normal(400, 25), class = "Intercept")
        ,prior(exponential(0.1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(morph_sst_blki,file = "Results/models/morph_sst_blki.RDS")

##########################################################################################
#### Fishing influence morphology ####
##########################################################################################

morph_fish_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  morphology,
                  std_catch,
                  paste0("std_catch_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x)))|>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("morphology ~ pop_id + std_catch"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "morphology ~ pop_id  + std_catch_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 50), class = "b")
        # ,prior(normal(0, 10), coef = "pop_idAtPuHjelmsoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuHornoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuRost"),
        # prior(normal(0, 10),  coef = "pop_idAtPuRunde")
        ,prior(normal(400, 25), class = "Intercept")
        ,prior(exponential(0.1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(morph_fish_atpu,file = "Results/models/morph_fish_atpu.RDS")

morph_fish_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  morphology,
                  std_catch,
                  paste0("std_catch_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x)))|>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("morphology ~ pop_id + std_catch"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "morphology ~ pop_id  + std_catch_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),  ~
                                  c(scale(.x,center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- brm(
      bf(bform),
      family = "gaussian",
      data = mc_dat,
      prior = c(
        prior(normal(0, 50), class = "b")
        # ,prior(normal(0, 10), coef = "pop_idAtPuHjelmsoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuHornoya"),
        # prior(normal(0, 10), coef = "pop_idAtPuRost"),
        # prior(normal(0, 10),  coef = "pop_idAtPuRunde")
        ,prior(normal(400, 25), class = "Intercept")
        ,prior(exponential(0.1), class = "sigma")
      ),
      cores = 2,
      chains = 2,
      iter = 2500,
      silent = 2,
      control = list(adapt_delta = 0.95, max_treedepth = 15),
      backend = "cmdstanr"
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(morph_fish_blki,file = "Results/models/morph_fish_blki.RDS")

##########################################################################################
#### SST influence behaviour ####
##########################################################################################

behav_sst_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  behaviour,
                  mean_sst_br,
                  paste0("mean_sst_br_lag", 1:6),
                  mean_wind_br,
                  paste0("mean_wind_br_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("behaviour ~ pop_id + mean_sst_br + mean_wind_br"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br,mean_wind_br), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br,mean_wind_br), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "behaviour ~ pop_id  + mean_sst_br_lag",
      l,
      "+ mean_wind_br_lag"
      ,l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(behav_sst_atpu,file = "Results/models/behav_sst_atpu.RDS")

behav_sst_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  behaviour,
                  mean_sst_br,
                  paste0("mean_sst_br_lag", 1:4),
                  mean_wind_br,
                  paste0("mean_wind_br_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("behaviour ~ pop_id + mean_sst_br + mean_wind_br"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br,mean_wind_br), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(mean_sst_br,mean_wind_br), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "behaviour ~ pop_id  + mean_sst_br_lag",
      l,
      "+ mean_wind_br_lag"
      ,l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_wind_br"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("mean_sst_br","mean_wind_br"),"_lag",l), ~sd(.x, na.rm = TRUE)))

  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_sst_br"), ~c(scale(.x, center = TRUE, scale = TRUE)))) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("mean_wind_br"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.95, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(behav_sst_blki,file = "Results/models/behav_sst_blki.RDS")

##########################################################################################
#### Fishing influence behaviour ####
##########################################################################################

behav_fish_atpu <- lapply(0:6, function(l){

  mod_data <- dag_data |>
    subset(species == "AtPu") |>
    dplyr::select(year,
                  behaviour,
                  std_catch,
                  paste0("std_catch_lag", 1:6),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x)))|>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("behaviour ~ pop_id + std_catch"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "behaviour ~ pop_id  + std_catch_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.975, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(behav_fish_atpu,file = "Results/models/behav_fish_atpu.RDS")

behav_fish_blki <- lapply(0:4,function(l){

  mod_data <- dag_data |>
    subset(species == "BlKi") |>
    dplyr::select(year,
                  behaviour,
                  std_catch,
                  paste0("std_catch_lag", 1:4),
                  pop_id,
                  pop_id_year,
                  mc_sim,
                  colony,
                  species) |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"),~log1p(.x)))|>
    na.omit()

  if (l == 0) {
    bform <- as.formula(paste0("behaviour ~ pop_id + std_catch"))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(c(std_catch), ~sd(.x, na.rm = TRUE)))

  } else{
    bform <- as.formula(paste0(
      "behaviour ~ pop_id  + std_catch_lag",
      l
    ))

    pred_mean <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~mean(.x, na.rm = TRUE)))

    pred_sd <- mod_data |>
      dplyr::reframe(dplyr::across(paste0(c("std_catch"),"_lag",l), ~sd(.x, na.rm = TRUE)))
  }

  mod_data <- mod_data |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("std_catch"), ~c(scale(.x, center = TRUE, scale = TRUE))))

  pb <- txtProgressBar(min = 0, max = max(mod_data$mc_sim), style = 3)

  mc_ls <- lapply(1:max(mod_data$mc_sim), function(i) {
    mc_dat <- mod_data  |>
      subset(mc_sim == i)

    mod <- ordbetareg::ordbetareg(
      brms::bf(bform),
      true_bounds = c(0, 1),
      data = mc_dat,
      dirichlet_prior = c(1, 1, 1),
      coef_prior_mean = 0,
      coef_prior_SD = 5,
      phi_prior = 0.1,
      chains = 2,
      iter = 2500,
      cores = 2,
      silent = 2,
      backend = "cmdstanr",
      control = list(adapt_delta = 0.975, #step_size = 0.01,
                     max_treedepth = 15)
    )

    prior_sens <-  priorsense::powerscale_sensitivity(mod,
                                                      variable = grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(mod), value = TRUE)) |>
      dplyr::mutate(mc_sim = i)

    marg <- marg_fn(mod, pred_sd, ndraws = 1000) |>
      dplyr::select(resp, drawid, draw, term) |>
      dplyr::mutate(mc_sim = i)

    marg_curves <- marg_curve_fn(mod, pred_sd, ndraws = 250) |>
      dplyr::select(resp, drawid, draw, .variable) |>
      dplyr::mutate(mc_sim = i)

    ll <- tryCatch(loo(mod,cores = 1), warning = function(w){conditionMessage(w)})

    #ll <- loo(mod, moment_match = TRUE)
    if(is.character(ll)){
      ll <- suppressMessages(loo(mod,  reloo = TRUE, reloo_args = list(cores = 1)))
    }

    setTxtProgressBar(pb, i)

    return(list(
      "model" = mod,
      "looic" = ll,
      "prior_sens" = prior_sens,
      "marg_effect" = marg,
      "marg_curves" = marg_curves
    ))
  })

  #https://discourse.mc-stan.org/t/how-would-loo-with-multiple-imputations-look-like/11998/2
  elpd_pointwise <- lapply(mc_ls, `[[`, "looic") |>
    lapply(function(i) {
      i$pointwise[, 'elpd_loo']
    }) |>
    purrr::list_transpose() |>
    lapply(function(i) {
      mean(exp(i))
    }) |>
    unlist() |>
    log()

  diags <- multiple_diag(lapply(mc_ls, `[[`, "model"), n_sims = max(mod_data$mc_sim)) |>
    dplyr::mutate(lag = l)

  prior_sens <- lapply(mc_ls, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_effect <- lapply(mc_ls, `[[`, "marg_effect") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  marg_curves <- lapply(mc_ls, `[[`, "marg_curves") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(lag = l)

  return(
    list("pred_mean" = pred_mean,
         "pred_sd" = pred_sd,
         "looic" = elpd_pointwise,
         "marg_effect" = marg_effect,
         "marg_curves" = marg_curves,
         "diagnostics" = diags,
         "prior_sens" = prior_sens
    ))
})

saveRDS(behav_fish_blki,file = "Results/models/behav_fish_blki.RDS")
