###########################################################################################
### Monte Carlo Behaviour model ###
###########################################################################################
#' @param rawdata Dataframe containing `species`, `colony`, `sex`, `individ_id`, `total_winter_dist`
#' @param iter The total number of iterations to run per chain.
#' @param warmup The number of warmup iterations to run per chain. By default if half `iter`.
#' @param chains The number of Markov chains to run.
#' @param thin The period between saved samples.
#' @param cores Number of parallelised cores.
#' @param adapt_delta The adaptation target acceptance statistic.
#' @param max_treedepth The maximum allowed tree depth for the NUTS engine.
#' @param step_size The initial step size for the discrete approximation to continuous Hamiltonian dynamics.
#' @param sims The number of Monte Carlo simulations to run.
#' @param draws The number of draws to return from the state-space interpolation.
#' @param recompile Boolean - should model be recompiled? Useful if Stan has been updated
#' @param show_messages

mc_behav <- function(rawdata,
                     season = "breeding",
                     iter = 2000,
                     warmup = NULL,
                     chains = 2,
                     thin = NULL,
                     chain_cores = 2,
                     adapt_delta = NULL,
                     max_treedepth = NULL,
                     step_size = NULL,
                     show_messages = TRUE,
                     sims = 100,
                     sim_cores = parallel::detectCores() / chain_cores,
                     draws = NULL,
                     recompile = FALSE,
                     ...) {
  spp <-  unique(rawdata[["species"]])
  col <- unique(rawdata[["colony"]])
  if (length(spp) != 1 | length(col) != 1) {
    stop("Only one bird species and colony is to be provided")
  }

  mod_data <- rawdata |>
    subset(season == season) |>
    tidyr::drop_na(dplyr::contains("std")) |> #need to drop first to allow proper ranking
    dplyr::mutate(sex = ifelse(sex == "M", 0, ifelse(sex == "F", 1, NA))) |>
    dplyr::arrange(individ_id) |>
    dplyr::mutate(id_rank = id.rank(individ_id)) |>
    dplyr::mutate(year1 = base::match(year, sort(unique(year)))) |> #need to rank years rather than simply subtract due to possibility of missing years
    dplyr::mutate(julian = as.numeric(format(date, "%j"))) |>
    dplyr::arrange(julian) |>
    dplyr::mutate(julian1 = base::match(julian, sort(unique(julian)))) |> #rank julian days
    dplyr::arrange(individ_id)

  if (is.null(warmup)) {
    warmup <- floor(iter / 2)
  }

  nsex <- table(mod_data$sex)

  if (length(nsex) < 2) {
    #drop sex term if no individuals of a sex measured
    model <- cmdstanr::cmdstan_model("Data/parameterised_models/stan_behaviour_time.stan", force_recompile = recompile)
  } else{
    model <- cmdstanr::cmdstan_model("Data/parameterised_models/stan_behaviour_time_sex.stan", force_recompile = recompile)
  }

  fit <- model$sample(
    data = list(
      N = NROW(mod_data),
      sex = ifelse(is.na(mod_data$sex), -1, mod_data$sex),
      B = max(mod_data$id_rank),
      bird = mod_data$id_rank,
      Yr = max(mod_data$year1),
      year1 = mod_data$year1,
      D = max(mod_data$julian1),
      day = mod_data$julian1,
      forag_time = mod_data$std_time_foraging_hrs
    ),
    iter_warmup = warmup,
    iter_sampling = iter - warmup,
    chains = chains,
    thin = thin,
    parallel_chains = chain_cores,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    step_size = step_size,
    show_messages = show_messages,
    init = 0,
    ...
  )

  # join_draws <- t(fit$draws(format = "matrix",variables = "Ypred")) |> #extract draws from fit object
  #   as.data.frame() |>
  #   dplyr::mutate(year = sort(unique(mod_data$year))) |>
  #   tidyr::complete(year = min(year):max(year))

  behav_draws <- t(fit$draws(format = "matrix", variables = "epred_forag")) |> #extract draws from fit object
    as.data.frame() |>
    dplyr::mutate(year = sort(unique(mod_data$year))) |>
    tidyr::complete(year = min(year):max(year))

  if (!any(is.na(behav_draws[, 2]))) {
    colnames(behav_draws) <- c("year", paste("draw", 1:(NCOL(behav_draws) -
                                                          1), sep = "_"))
    return(behav_draws)
  }

  cl <- parallel::makeCluster(sim_cores)
  doParallel::registerDoParallel(cl)

  if (is.null(sims)) {
    draw_cols <- grep("year", colnames(behav_draws), invert = TRUE)

    monte_carlo <- foreach::foreach(i = draw_cols, .packages = c("cmdstanr")) %dorng% {
      y_z <- unlist(behav_draws[, i])

      misy_z <- table(is.na(y_z))
      Nobs <- misy_z[1]
      N_mis <- misy_z[2]
      iiobs <- which(!is.na(y_z))
      iimis <- which(is.na(y_z))
      y_obs <- y_z[iiobs]

      if (is.null(warmup)) {
        warmup <- floor(iter / 2)
      }

      model_ss <- cmdstanr::cmdstan_model("Data/parameterised_models/uni_ss_ordbeta_noncentered.stan", force_recompile = recompile)

      fit_ss <- model_ss$sample(
        data = list(
          N_obs = Nobs,
          N_mis = ifelse(is.na(N_mis), 0, N_mis),
          ii_obs = iiobs,
          ii_mis = iimis,
          y_obs = y_obs
        ),
        iter_warmup = warmup,
        iter_sampling = iter - warmup,
        chains = chains,
        thin = thin,
        parallel_chains = chain_cores,
        adapt_delta = adapt_delta,
        max_treedepth = max_treedepth,
        step_size = step_size,
        show_messages = show_messages
      )

      ss_draws <- t(fit_ss$draws(format = "matrix", variables = "y"))

      if (!is.null(draws)) {
        sample_cols <- sample(1:NCOL(ss_draws), draws, replace = FALSE) #draw timeseries from sample dataframe
      } else{
        sample_cols <- 1:NCOL(ss_draws) #or draw all timeseries
      }

      ss_draws <- ss_draws[, sample_cols]
      colnames(ss_draws) <- paste("draw", 1:NCOL(ss_draws), sep = "_")
      out <- data.frame("year" = behav_draws$year, ss_draws)
      rownames(out) <- NULL

      return(out)

    }
  } else{
    monte_carlo <- foreach::foreach(i = 1:sims, .packages = c("cmdstanr")) %dorng% {
      y <- apply(
        subset(behav_draws, select = -year),
        1,
        FUN = function(x) {
          sample(x, size = 1)
        }
      )

      if (!any(is.na(y))) {
        #if no NAs in sample, return estimation
        return(data.frame(year = behav_draws$year, .value = y))
      }

      y_z <- y
      misy_z <- table(is.na(y_z))
      Nobs <- misy_z[1]
      N_mis <- misy_z[2]
      iiobs <- which(!is.na(y_z))
      iimis <- which(is.na(y_z))
      y_obs <- y_z[iiobs]

      if (is.null(warmup)) {
        warmup <- floor(iter / 2)
      }

      model_ss <- cmdstanr::cmdstan_model("Data/parameterised_models/uni_ss_ordbeta_noncentered.stan", force_recompile = recompile)

      fit_ss <- model_ss$sample(
        data = list(
          N_obs = Nobs,
          N_mis = ifelse(is.na(N_mis), 0, N_mis),
          ii_obs = iiobs,
          ii_mis = iimis,
          y_obs = y_obs
        ),
        iter_warmup = warmup,
        iter_sampling = iter - warmup,
        chains = chains,
        thin = thin,
        parallel_chains = chain_cores,
        adapt_delta = adapt_delta,
        max_treedepth = max_treedepth,
        step_size = step_size,
        show_messages = show_messages
      )

      ss_draws <- t(fit_ss$draws(format = "matrix", variables = "y"))

      if (!is.null(draws)) {
        sample_cols <- sample(1:NCOL(ss_draws), draws, replace = FALSE) #draw timeseries from sample dataframe
      } else{
        sample_cols <- 1:NCOL(ss_draws) #or draw all timeseries
      }

      ss_draws <- ss_draws[, sample_cols]
      colnames(ss_draws) <- paste("draw", 1:NCOL(ss_draws), sep = "_")
      out <- data.frame("year" = behav_draws$year, ss_draws)
      rownames(out) <- NULL

      return(out)

    }
  }

  parallel::stopCluster(cl)

  return(monte_carlo)
}

id.rank = function(x) {
  n = length(x)
  pp = c(1, rep(0, n - 1))
  for (i in 2:n) {
    if (x[i] == x[i - 1])
      pp[i] = pp[i - 1]
    else
      pp[i] = pp[i - 1] + 1
  }
  pp
}
