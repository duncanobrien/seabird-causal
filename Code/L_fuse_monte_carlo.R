############################################################################
## Preamble
############################################################################

library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)
library(foreach)

source("Code/utilities/construct_mc.R")
source("Code/utilities/fuse_posteriors.R")

set.seed(333)

abundance_mc <- readRDS("Data/Interpolation/OutputDat_Abun_mc.RDS")
breeding_success_mc <- readRDS("Data/Interpolation/OutputDat_BS_mc.RDS")
morphology_mc <- readRDS("Data/Interpolation/OutputDat_Morpho_mc.RDS")
cmr_mc <- readRDS("Data/Interpolation/OutputDat_CMR_mc.RDS")
distance_mc <- readRDS("Data/Interpolation/OutputDat_Behav_dist_mc.RDS")
behav_mc <- readRDS("Data/Interpolation/OutputDat_Behav_mc.RDS")

############################################################################
## Combine monte carlo simulations and save out
############################################################################

complete_pops <- Reduce(intersect, list(
  names(abundance_mc),
  names(cmr_mc),
  names(breeding_success_mc),
  names(morphology_mc),
  names(behav_mc)
  #,names(distance_mc)
)) #identify populations shared across all dimensions


complete_data <- lapply(list(
  abundance_mc,
  cmr_mc,
  breeding_success_mc,
  morphology_mc,
  behav_mc
  #,distance_mc
), function(x) {
  x[complete_pops] |>
    lapply(function(pop) {
      fuse_posteriors(pop, ndraws = 1000, n.cores = 4)
    })
}) |>
  `names<-`(c(
    "abundance",
    "survival",
    "breeding_success",
    "morphology",
    "behaviour"
    #,"distance"
  )) |>
  purrr::list_transpose()  #rearrange list so that population becomes the top element

timeline_vars <- c("behaviour",
                   #distance,
                   "morphology",
                   "breeding_success",
                   "survival",
                   "abundance")

timeline_data <- lapply(complete_data, function(x) {
  mc_matrix <- construct_mc(x[names(x) %in% timeline_vars], pairwise = FALSE, order = timeline_vars)

  return(mc_matrix)
})

saveRDS(timeline_data, "Data/fused_timeline_data.RDS")
