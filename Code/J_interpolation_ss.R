##########################################################################################
#### Preamble ####
##########################################################################################

library(dplyr)
library(tidyr)
library(pbmcapply)
library(ggplot2)
library(patchwork)

source("Code/J_clean_data.R")
source("Code/utilities/mc_interp.R")

##########################################################################################
#### Sensitivity analysis breeding success ####
##########################################################################################

max_bs_nas <- breeding_success |>
  dplyr::group_by(species, colony) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  tidyr::complete(year = min(year):max(year)) |>
  dplyr::summarise(na_run = tryCatch(
    max(rle(is.na(bs))$length[rle(is.na(bs))$values]),
    warning = function(w) {
      0
    }
  )) |> #count runs of NAs, which is, "if warnings generated implies 0 NAs"
  dplyr::ungroup()

uncorrupted_bs_ts <- subset(max_bs_nas, na_run == 0) #identify complete time series

sensitivity_bs_data <- breeding_success |>
  subset(
    interaction(colony, species) %in% interaction(uncorrupted_bs_ts$colony, uncorrupted_bs_ts$species)
  ) #using those complete time series...

params_bs <- expand.grid(x = unique(
  interaction(sensitivity_bs_data$colony, sensitivity_bs_data$species)
), y = 1:5) #...create parameter grid of species, colony and how many datapoints to corrupt

test_bs_data <- do.call("rbind", lapply(1:100, function(iter) {
  #corrupt timeseries across parameter space
  do.call("rbind", lapply(1:NROW(params_bs), function(x) {
    dat <- subset(sensitivity_bs_data,
                  interaction(colony, species) == params_bs[x, 1]) #select the focal colony and species
    dat <- dat[order(dat$year), ] #ensure in ascending year order
    ints_tmp <- sample(2:(length(dat$bs) - params_bs[x, 2] - 1), 1) #randomly sample a start index which cannot be the first or last (minus length of corruption run)
    ints <- ints_tmp:(ints_tmp + params_bs[x, 2] - 1) #define NA indices
    dat$corrupted_ts <- dat$bs
    dat$corrupted_ts[ints] <- NA #corrupt indices
    dat$corruption <- params_bs[x, 2]
    return(dat)
  })) |>
    dplyr::mutate(iter = iter)
}))

test_bs_data_ls <- split(
  #split corrupted data in to separate time series
  test_bs_data,
  paste(
    test_bs_data$species,
    test_bs_data$colony,
    test_bs_data$corruption,
    test_bs_data$iter
  )
)

sensitivity_bs_interp <- do.call("rbind",pbmcapply::pbmclapply(
  X = test_bs_data_ls, FUN = function(x){
    data.frame(
      "species" = unique(x$species),
      "colony" = unique(x$colony),
      "corruption" = unique(x$corruption),
      "iter" = unique(x$iter),
      "bs" = x$bs,
      "corrupted_ts" = x$corrupted_ts,
      mc_ss(
        subset(x, select = c(year, corrupted_ts)),
        family = "ordbeta",
        iter = 2000,
        draws = 100,
        chains = 4,
        chain_cores = 4,
        show_messages = FALSE
      )
    ) |>
      dplyr::mutate(miss_data = ifelse(is.na(corrupted_ts), TRUE, FALSE))
  },mc.cores = 8)) |>
  tidyr::pivot_longer(dplyr::contains("draw"),
                      names_to = "draw",
                      values_to = ".value") |>
  dplyr::mutate(error = abs(bs - .value))

sensitivity_bs_analysis <- subset(sensitivity_bs_interp, is.na(corrupted_ts))

sensitivity_bs_avg <- sensitivity_bs_analysis |>
  dplyr::reframe(
    max_error = max(error),
    median_error = round(median(error), digits = 2),
    lwr_error = round(quantile(error,probs = 0.05), digits = 2),
    upr_error = round(quantile(error,probs = 0.95), digits = 2),
    .by = c(corruption)
  )

saveRDS(sensitivity_bs_analysis,"Data/Interpolation/sensitivity/OutputDat_BS_analysis.RDS")
write.csv(sensitivity_bs_avg,"Data/Interpolation/sensitivity/OutputDat_BS_analysis_average.csv", row.names = FALSE)

ggplot(
  sensitivity_bs_analysis |>
    subset(draw %in% paste("draw", 1:5, sep = "_")),
  aes(
    x = draw,
    y = error,
    col = draw,
    fill = draw
  )
) +
  geom_violin() + geom_boxplot(width = 0.1,
                               col = "black",
                               outliers = FALSE) +
  facet_wrap(~ corruption) +
  theme_bw() #suggests kalman_arima_imp(which is ~ linear)/linear interpolation

ggplot(sensitivity_bs_interp |>
         subset(draw %in% paste("draw", 1:5, sep = "_")  & iter %in% 1:5 & corruption == 5),
       aes(x = year, y = bs), col = "black") +
  geom_line(
    data = sensitivity_bs_interp |>
      subset(draw %in% paste("draw", 1:5, sep = "_")  & iter %in% 1:5 & corruption == 5),
    aes(
      y = .value,
      col = draw,
      group = interaction(colony, species, corruption, iter, draw)
    ),
    alpha = 0.2
  ) +
  geom_point(
    data = sensitivity_bs_analysis |>
      subset(draw %in% paste("draw", 1:5, sep = "_")  & iter %in% 1:5 & corruption == 5),
    aes(y = .value, col = draw),
    size = 1,
    alpha = 0.2
  ) +
  geom_line() +
  facet_grid(iter ~ interaction(species, colony)) + theme_bw()

##########################################################################################
#### Sensitivity analysis abundance ####
##########################################################################################

max_abundance_nas <- abundances |>
  dplyr::group_by(species, colony) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  tidyr::complete(year = min(year):max(year)) |>
  dplyr::summarise(na_run = tryCatch(
    max(rle(is.na(tot_count))$length[rle(is.na(tot_count))$values]),
    warning = function(w) {
      0
    }
  )) |> #count runs of NAs, which is warnings generated implies 0 NAs
  dplyr::ungroup()

uncorrupted_abundance_ts <- subset(max_abundance_nas, na_run == 0) |>
  subset(paste(species,colony) != "AtPu Rost") #drop Rost Puffins as anomalously large population size breaks generic model, and doesn't need interpolation

sensitivity_abundance_data <- abundances |>
  subset(
    interaction(colony, species) %in% interaction(
      uncorrupted_abundance_ts$colony,
      uncorrupted_abundance_ts$species
    )
  )

params_abundance <- expand.grid(x = unique(
  interaction(
    sensitivity_abundance_data$colony,
    sensitivity_abundance_data$species
  )
), y = 1:5)

test_abundance_data <- do.call("rbind", lapply(1:100, function(iter) {
  do.call("rbind", lapply(1:NROW(params_abundance), function(x) {
    dat <- subset(sensitivity_abundance_data,
                  interaction(colony, species) == params_abundance[x, 1])
    dat <- dat[order(dat$year), ]
    ints_tmp <- sample(2:(length(dat$tot_count) - params_abundance[x, 2] -
                            1), 1) #
    ints <- ints_tmp:(ints_tmp + params_abundance[x, 2] - 1)
    dat$corrupted_ts <- dat$tot_count
    dat$corrupted_ts[ints] <- NA
    dat$corruption <- params_abundance[x, 2]
    return(dat)
  })) |>
    dplyr::mutate(iter = iter)
}))

test_abundance_data_ls <- split(
  test_abundance_data,
  paste(
    test_abundance_data$species,
    test_abundance_data$colony,
    test_abundance_data$corruption,
    test_abundance_data$iter
  )
)

sensitivity_abundance_interp <- do.call("rbind",pbmcapply::pbmclapply(
  X = test_abundance_data_ls, FUN = function(x){
    data.frame(
      "species" = unique(x$species),
      "colony" = unique(x$colony),
      "corruption" = unique(x$corruption),
      "iter" = unique(x$iter),
      "tot_count" = x$tot_count,
      "corrupted_ts" = x$corrupted_ts,
      mc_ss(
        subset(x, select = c(year, corrupted_ts)),
        family = "poisson",
        iter = 2000,
        draws = 100,
        chains = 4,
        chain_cores = 4,
        show_messages = FALSE
      )
    ) |>
      dplyr::mutate(miss_data = ifelse(is.na(corrupted_ts), TRUE, FALSE))
  },mc.cores = 8)) |>
  tidyr::pivot_longer(dplyr::contains("draw"),
                      names_to = "draw",
                      values_to = ".value") |>
  dplyr::mutate(error = abs(tot_count - .value))

sensitivity_abundance_analysis <- subset(
  sensitivity_abundance_interp,
  is.na(corrupted_ts))

sensitivity_abundance_avg <- sensitivity_abundance_analysis |>
  dplyr::reframe(
    max_error = max(error),
    median_error = round(median(error), digits = 2),
    lwr_error = round(quantile(error,probs = 0.05), digits = 2),
    upr_error = round(quantile(error,probs = 0.95), digits = 2),
    .by = c(corruption)
  )

saveRDS(sensitivity_abundance_analysis,"Data/Interpolation/sensitivity/OutputDat_Abun_analysis.RDS")
write.csv(sensitivity_abundance_avg,"Data/Interpolation/sensitivity/OutputDat_Abun_analysis_average.csv", row.names = FALSE)

ggplot(
  sensitivity_abundance_analysis |>
    subset(draw %in% paste("draw", 1:5, sep = "_")),
  aes(
    x = draw,
    y = error,
    col = draw,
    fill = draw
  )
) +
  geom_violin() + geom_boxplot(width = 0.1,
                               col = "black",
                               outliers = FALSE) +
  coord_cartesian(ylim = c(0,500)) +
  facet_wrap(~ corruption) +
  theme_bw() #suggests kalman_arima_imp(which is ~ linear)/linear interpolation

ggplot(sensitivity_abundance_interp |>
         subset(draw %in% paste("draw", 1:5, sep = "_")  & iter %in% 1:5 & corruption == 5),
       aes(x = year, y = tot_count), col = "black") +
  geom_line(
    data = sensitivity_abundance_interp |>
      subset(draw %in% paste("draw", 1:5, sep = "_")  & iter %in% 1:5 & corruption == 5),
    aes(
      y = .value,
      col = draw,
      group = interaction(colony, species, corruption, iter, draw)
    ),
    alpha = 0.2
  ) +
  geom_point(
    data = sensitivity_abundance_analysis |>
      subset(draw %in% paste("draw", 1:5, sep = "_")  & iter %in% 1:5 & corruption == 5),
    aes(y = .value, col = draw),
    size = 1,
    alpha = 0.2
  ) +
  geom_line() +
  facet_grid(iter ~ interaction(species, colony)) + theme_bw()

##########################################################################################
#### Interpolate ####
##########################################################################################

abundances_interp <- abundances |>
  dplyr::group_by(species, colony) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  dplyr::mutate(tot_count_imp = brownian_bridge(
    tot_count,
    sigma = 0.5,
    na.trim.side = "left",
    seed = 123
  )) |>
  dplyr::ungroup() |>
  dplyr::mutate(miss_data = ifelse(is.na(tot_count), TRUE, FALSE))

breeding_success_interp <- breeding_success |>
  dplyr::group_by(species, colony) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  dplyr::mutate(bs_imp = ifelse(
    species == "AtPu",
    brownian_bridge(
      bs,
      sigma = 0.5,
      bounds = c(0, 1),
      na.trim.side = "left",
      seed = 123
    ),
    brownian_bridge(
      bs,
      sigma = 0.5,
      bounds = c(0, 2),
      na.trim.side = "left",
      seed = 123
    )
  )) |>
  dplyr::ungroup() |>
  dplyr::mutate(miss_data = ifelse(is.na(bs), TRUE, FALSE))

morphology_interp <- morphology_est |>
  as.data.frame() |>
  dplyr::group_by(species, colony) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  tidyr::complete(year = min(year):max(year)) |>
  dplyr::mutate(est_weight_imp = brownian_bridge(
    est_weight,
    sigma = 0.5,
    bounds = NULL,
    na.trim.side = "left",
    seed = 123
  )) |>
  dplyr::ungroup() |>
  dplyr::mutate(miss_data = ifelse(is.na(est_weight), TRUE, FALSE))

cmr_interp <- cmr_est |>
  as.data.frame() |>
  dplyr::group_by(species, colony) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  tidyr::complete(year = min(year):max(year)) |>
  dplyr::mutate(est_surv_imp = brownian_bridge(
    est_surv,
    sigma = 0.5,
    bounds = c(0, 1),
    na.trim.side = "left",
    seed = 123
  )) |>
  dplyr::ungroup() |>
  dplyr::mutate(miss_data = ifelse(is.na(est_surv), TRUE, FALSE))

##########################################################################################
#### Visualise interpolation methods ####
##########################################################################################

colony_subset <- subset(abundances_interp, interaction(colony, species) != "Rost.AtPu")

p1 <- ggplot(colony_subset) +
  geom_path(aes(x = year, y = tot_count_imp),
            col = "blue",
            alpha = 0.3) +
  geom_point(
    data = subset(colony_subset, miss_data == TRUE),
    aes(x = year, y = tot_count_imp),
    col = "blue"
  ) +
  geom_point(aes(x = year, y = tot_count),
             col = "black",
             alpha = 0.5) +
  geom_line(aes(x = year, y = tot_count),
            col = "black",
            alpha = 0.8) +
  facet_grid(species ~ colony, scales = "free_y") + theme_bw()

p2 <- ggplot(breeding_success_interp) +
  geom_path(aes(x = year, y = bs_imp), col = "red", alpha = 0.3) +
  geom_point(
    data = subset(breeding_success_interp, miss_data == TRUE),
    aes(x = year, y = bs_imp),
    col = "red"
  ) +
  geom_point(aes(x = year, y = bs), col = "black", alpha = 0.5) +
  geom_line(aes(x = year, y = bs), col = "black", alpha = 0.8) +
  facet_grid(species ~ colony, scales = "free_y") + theme_bw()

p3 <- ggplot(morphology_interp) +
  geom_path(aes(x = year, y = est_weight_imp),
            col = "maroon",
            alpha = 0.3) +
  geom_point(
    data = subset(morphology_interp, miss_data == TRUE),
    aes(x = year, y = est_weight_imp),
    col = "maroon"
  ) +
  geom_point(aes(x = year, y = est_weight),
             col = "black",
             alpha = 0.5) +
  geom_line(aes(x = year, y = est_weight),
            col = "black",
            alpha = 0.8) +
  facet_grid(species ~ colony, scales = "free_y") + theme_bw()

p4 <- ggplot(cmr_interp) +
  geom_path(aes(x = year, y = est_surv_imp),
            col = "purple",
            alpha = 0.3) +
  geom_point(
    data = subset(cmr_interp, miss_data == TRUE),
    aes(x = year, y = est_surv_imp),
    col = "purple"
  ) +
  geom_point(aes(x = year, y = est_surv),
             col = "black",
             alpha = 0.5) +
  geom_line(aes(x = year, y = est_surv),
            col = "black",
            alpha = 0.8) +
  facet_grid(species ~ colony, scales = "free_y") + theme_bw()

p1 / p2 / p3

##########################################################################################
#### Merge completed datasets ####
##########################################################################################

complete_data <- Reduce(
  function(x, y)
    base::merge(
      x = x,
      y = y,
      by = c("species", "colony", "year"),
      all.x = T,
      all.y = F
    ),
  list(
    subset(abundances_interp, select = -miss_data),
    subset(breeding_success_interp, select = -miss_data),
    subset(morphology_interp, select = -miss_data),
    subset(cmr_interp, select = -miss_data),
    sst
  )
) |>
  dplyr::group_by(species, colony) |>
  dplyr::filter(any(!is.na(tot_count_imp)) &
                  any(!is.na(bs_imp)) &
                  any(!is.na(est_weight_imp)) &
                  any(!is.na(est_surv_imp))) |> #keep populations with data in all three dimensions
  tidyr::drop_na(tot_count_imp, bs_imp, est_weight_imp, est_surv_imp) |>
  dplyr::select(
    colony,
    species,
    year,
    tot_count_imp,
    bs_imp,
    est_weight_imp,
    est_surv_imp,
    dplyr::contains("sst")
  ) |>
  dplyr::ungroup()

write.csv(complete_data,
          "Data/OutputDat_Imputed_Abun_BS_Morpho_CMR_SST.csv")

ggplot(
  complete_data |>
    dplyr::mutate(
      tot_count_imp = ifelse(
        interaction(species, colony) == "AtPu.Rost",
        tot_count_imp / 100,
        tot_count_imp
      )
    ) |> #scale Rost AtPu counts as I don't trust them yet
    tidyr::pivot_longer(
      dplyr::contains("imp") | dplyr::contains("sst"),
      names_to = "variable",
      values_to = "value"
    ),
  aes(x = year, y = value, col = colony)
) +
  geom_point() +
  geom_line() +
  facet_grid(variable ~ species, scales = "free") + theme_bw()
