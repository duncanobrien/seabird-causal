##########################################################################################
#### Preamble ####
##########################################################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(cmdstanr)
library(patchwork)
library(foreach)
library(doRNG)

source("Code/I_clean_data.R")
source("Code/utilities/mc_mass_mod.R")
source("Code/utilities/mc_surv_mod.R")
source("Code/utilities/mc_dist_mod.R")
source("Code/utilities/mc_behav_mod.R")
source("Code/utilities/mc_interp.R")

set.seed(99)

##########################################################################################
#### Fit morphology, survival and distance bayesian models ####
##########################################################################################

morphology_mod <- split(morphology, paste(morphology$species, morphology$colony)) |>
  lapply(function(x) {
    mc_mass(
      rawdata = x,
      phenology = phenology,
      iter = 2500,
      warmup = 2000,
      max_treedepth = 15,
      adapt_delta = 0.95,
      refresh = 500,
      chains = 4,
      chain_cores = 4,
      sims = NULL,
      sim_cores = 2,
      sim_iter = 2000,
      sim_warmup = 1000,
      sim_chains = 2,
      sim_chain_cores = 2,
      draws = NULL,
      recompile = FALSE
    )
  }) #minor warnings for Rost BlKi due to very few measurements in 2012

saveRDS(morphology_mod,"Data/Interpolation/OutputDat_Morpho_mc.RDS")

cmr_mod <- split(cmr, paste(cmr$species, cmr$colony)) |>
  lapply(function(x) {
    mc_surv(
      rawdata = x,
      iter = 2500,
      warmup = 500,
      max_treedepth = 15,
      adapt_delta = 0.925,
      refresh = 500,
      chains = 2,
      chain_cores = 2,
      sims = NULL,
      sim_cores = 3,
      draws = NULL,
      recompile = FALSE
    )
  })

distance_mod <- split(behaviour_dist, paste(behaviour_dist$species, behaviour_dist$colony)) |>
  lapply(function(x) {
    mc_dist(
      rawdata = x,
      iter = 2000,
      warmup = 1000,
      max_treedepth = 15,
      adapt_delta = 0.99,
      refresh = 500,
      chains = 2,
      chain_cores = 2,
      sims = NULL,
      sim_cores = 3,
      draws = NULL,
      recompile = FALSE
    )
  })

behav_mod <- split(behaviour_prop, paste(behaviour_prop$species, behaviour_prop$colony)) |>
  lapply(function(x) {
    print( unique(paste(x$species, x$colony)))
    mc_behav(
      rawdata = x |>
        subset(std_time_foraging_hrs >0),
      season = "breeding",
      iter = 2000,
      warmup = 1000,
      max_treedepth = 15,
      adapt_delta = 0.975,
      refresh = 500,
      chains = 2,
      chain_cores = 2,
      sims = NULL,
      sim_cores = 3,
      draws = NULL,
      recompile = FALSE
    )
  })

saveRDS(morphology_mod,"Data/Interpolation/OutputDat_Morpho_mc.RDS")
saveRDS(cmr_mod,"Data/Interpolation/OutputDat_CMR_mc.RDS")
saveRDS(distance_mod,"Data/Interpolation/OutputDat_Behav_dist_mc.RDS")
saveRDS(behav_mod,"Data/Interpolation/OutputDat_Behav_mc.RDS")

##########################################################################################
#### Fit interpolating state-space models on the other Timeline dimensions ####
##########################################################################################

abundance_mc <- split(abundances, paste(abundances$species, abundances$colony)) |>
  lapply(function(x) {
    mc_ss(
      rawdata = subset(x,select = c(year,tot_count)),
      family = "poisson",
      iter = 2000,
      warmup = 1000,
      adapt_delta = 0.975,
      max_treedepth = 15,
      refresh = 500,
      chains = 2,
      chain_cores = 2,
      draws = NULL,
      recompile = FALSE
    )
  })

breeding_success_mc <- split(breeding_success, paste(breeding_success$species, breeding_success$colony)) |>
  lapply(function(x) {
    mc_ss(
      rawdata = subset(x,select = c(year,bs,species)),
      family = "ordbeta",
      iter = 2000,
      warmup = 1000,
      adapt_delta = 0.99,
      refresh = 500,
      chains = 2,
      chain_cores = 2,
      draws = NULL,
      recompile = FALSE
    )
  })

saveRDS(abundance_mc,"Data/Interpolation/OutputDat_Abun_mc.RDS")
saveRDS(breeding_success_mc,"Data/Interpolation/OutputDat_BS_mc.RDS")
