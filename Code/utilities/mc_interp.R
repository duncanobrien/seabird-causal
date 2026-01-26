###########################################################################################
### Monte Carlo State-Space model ###
###########################################################################################
#' @param rawdata Dataframe containing `year`, and second column to be interpolated.
#' @param iter The total number of iterations to run per chain.
#' @param warmup The number of warmup iterations to run per chain. By default if half `iter`.
#' @param chains The number of Markov chains to run.
#' @param thin The period between saved samples.
#' @param cores Number of parallelised cores.
#' @param adapt_delta The adaptation target acceptance statistic.
#' @param max_treedepth The maximum allowed tree depth for the NUTS engine.
#' @param step_size The initial step size for the discrete approximation to continuous Hamiltonian dynamics.
#' @param recompile Boolean - should model be recompiled? Useful if Stan has been updated
#' @param show_messages

mc_ss <- function(rawdata,
                  family = "gaussian",
                  iter = 2000,
                  warmup = NULL,
                  chains = 2,
                  thin = NULL,
                  chain_cores = 2,
                  adapt_delta = NULL,
                  max_treedepth = NULL,
                  step_size = NULL,
                  show_messages = TRUE,
                  draws = NULL,
                  recompile = FALSE,
                  ...) {
  rawdata <- rawdata |>
    dplyr::arrange(year) |>
    tidyr::complete(year = min(year):max(year)) #ensure timeseries is complete, with NAs for missing years

  family <- match.arg(family,
                      choices = c("gaussian", "poisson", "ordbeta", "gamma", "weibull"))

  ts <- rawdata[[2]]

  if (!any(is.na(ts))) {
    #if no NAs in sample, return estimation
    return(data.frame(year = rawdata$year, .value = ts))
  }

  if (family == "gaussian") {
    if (all(na.omit(ts) < 0)) {
      ts <- -1 * ts #safety step that may not be required
    }
    ts_z <- (ts - mean(ts, na.rm = T)) / sd(ts, na.rm = T)
    model_ss <- cmdstanr::cmdstan_model("Data/parameterised_models/uni_ss_gaussian_noncentered.stan", force_recompile = recompile)
  } else if (family == "ordbeta") {
    if (any(ts > 1, na.rm = TRUE) | (unique(rawdata$species) == "BlKi")) {
      ts_z <- ts / 2
    } else{
      ts_z <- ts
    }
    model_ss <- cmdstanr::cmdstan_model("Data/parameterised_models/uni_ss_ordbeta_noncentered.stan", force_recompile = recompile)
  } else if (family == "poisson") {
    ts_z <- as.integer(ts)
    model_ss <- cmdstanr::cmdstan_model("Data/parameterised_models/uni_ss_poisson_noncentered.stan", force_recompile = recompile)
  } else if (family == "gamma") {
    ts_z <- ts
    model_ss <- cmdstanr::cmdstan_model("Data/parameterised_models/uni_ss_gamma_noncentered.stan", force_recompile = recompile)
  } else if (family == "weibull") {
    ts_z <- ts
    model_ss <- cmdstanr::cmdstan_model("Data/parameterised_models/uni_ss_weibull_noncentered.stan", force_recompile = recompile)
  }

  misy_z <- table(is.na(ts_z)) #find counts of missing vs non-missing values
  Nobs <- misy_z[1] #how many non-missing
  N_mis <- misy_z[2] #how many missing
  iiobs <- which(!is.na(ts_z)) #label observed indices
  iimis <- which(is.na(ts_z)) #label missing indices
  y_obs <- ts_z[iiobs] #subset timeseries to observed values only

  if (is.null(warmup)) {
    warmup <- floor(iter / 2)
  }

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
    show_messages = show_messages,
    ...)

  if (family == "poisson") {

    ss_draws <- fit_ss$draws(format = "matrix", variables = "y_pred") #as cannot interpolate in the linear predictor for integer/transformed data, must predict new values
    draw_info <- posterior::summarise_draws(ss_draws,  ~quantile(.x, probs = c(0.95))) #estiamate
    ss_draws <- t(ss_draws[sapply(1:NROW(ss_draws),function(x){
      !any(ss_draws[x,iimis] > draw_info$`95%`[iimis])
    }),]) #drop estimates that are outside 95% credible interval. This prevents excessive estimates

    ss_draws[iiobs, ] <- y_obs #but y_pred predicts for all time points whereas we are only interested in the missing time points
  } else{
    ss_draws <- t(fit_ss$draws(format = "matrix", variables = "y"))
  }
  if (family == "gaussian") {
    if (all(na.omit(ts) < 0)) {
      ss_draws <- -1 * ss_draws #unscale
    }
    ss_draws <- (ss_draws * sd(ts, na.rm = T)) + mean(ts, na.rm = T) #unscale scaled predictions
  }
  if (family == "ordbeta") {
    if(any(ts > 1, na.rm = TRUE) | (unique(rawdata$species) == "BlKi")){
    ss_draws <- ss_draws * 2 #unscale scaled predictions
    }
  }

  if(!is.null(draws)){
    sample_cols <- sample(1:NCOL(ss_draws),draws,replace = FALSE) #draw timeseries from sample dataframe
  }else{
    sample_cols <- 1:NCOL(ss_draws) #or draw all timeseries
  }

  ss_draws <- ss_draws[,sample_cols]
  colnames(ss_draws) <- paste("draw",1:NCOL(ss_draws),sep = "_")
  out <-data.frame("year" = rawdata$year, ss_draws)
  rownames(out) <- NULL
  return(out)

}
