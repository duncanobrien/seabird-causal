###########################################################################################
### jointmod_mass function ###
###########################################################################################
#' @param rawdata Dataframe containing `species`, `colony`, `cdate_yday`, `sex`, `id`, `weight`, `scull`.
#' @param phenology Dataframe of phenologies for each species/colony. Must contain: `species`, `colony`, `med_laydat` and `med_fleddat`.
#' @param iter The total number of iterations to run per chain.
#' @param warmup The number of warmup iterations to run per chain. By default if half `iter`.
#' @param chains The number of Markov chains to run.
#' @param thin The period between saved samples.
#' @param cores Number of parallelised cores.
#' @param adapt_delta The adaptation target acceptance statistic.
#' @param max_treedepth The maximum allowed tree depth for the NUTS engine.
#' @param step_size The initial step size for the discrete approximation to continuous Hamiltonian dynamics.
#' @param show_messages

jointmod_mass <- function(rawdata,
                          phenology,
                          iter = 2000,
                          warmup = NULL,
                          chains = 2,
                          thin = NULL,
                          cores = 2,
                          adapt_delta = NULL,
                          max_treedepth = NULL,
                          step_size = NULL,
                          show_messages = TRUE,
                          ...) {

  spp <-  unique(rawdata[["species"]])
  col <- unique(rawdata[["colony"]])
  if (length(spp) != 1 | length(col) != 1) {
    stop("Only one bird species and colony is to be provided")
  }

  med_laydat <- subset(phenology, species == spp &
                         colony == col)[["median_laying_date"]]

  med_fleddat <- subset(phenology, species == spp &
                          colony == col)[["median_fledging_date"]]

  mod_data <- subset(rawdata, cdate_yday %in% (med_laydat:med_fleddat)) |>
    tidyr::drop_na(weight, scull) |> #need to drop first to allow proper ranking
    dplyr::mutate(sex = ifelse(sex == "M", 0, ifelse(sex == "F", 1, NA))) |>
    dplyr::arrange(id) |>
    dplyr::mutate(id_rank = id.rank(id)) |>
    dplyr::mutate(year1 =  base::match(year, sort(unique(year)))) |> #need to rank years rather than simply subtract due to possibility of missing years
    dplyr::mutate(day = cdate_yday - med_fleddat) |>
    dplyr::mutate(day1 =  base::match(day, sort(unique(day)))) #need to rank days rather than simply subtract due to possibility of missing days

  if (is.null(warmup)) {
    warmup <- floor(iter / 2)
  }

  resightings <- table(mod_data$id_rank)

  if(sum(resightings == 1)/length(resightings) >0.9){ #drop size re if majority of birds only measured once
  model <- cmdstanr::cmdstan_model("Data/parameterised_models/stan_mass_noncentered.stan")
  }else{
    model <- cmdstanr::cmdstan_model("Data/parameterised_models/stan_mass_noncentered_re.stan")
  }

  fit <- model$sample(
    data = list(
      N_modW = NROW(mod_data),
      day_modW = mod_data$day1,
      D_modW = max(mod_data$day1),
      sex_modW = ifelse(is.na(mod_data$sex), -1, mod_data$sex),
      B_modW = max(mod_data$id_rank),
      bird_modW = mod_data$id_rank,
      Yr_modW = max(mod_data$year1),
      year1_modW = mod_data$year1,
      Weight_modW = mod_data$weight,
      Size_modW = mod_data$scull
    ),
    iter_warmup = warmup,
    iter_sampling = iter - warmup,
    chains = chains,
    thin = thin,
    parallel_chains = cores,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    step_size = step_size,
    show_messages = show_messages,
    init = function() list(sigma_weight = 25),
    ...
  )

  out <- t(fit$draws(format = "matrix")) |> #extract draws from fit object
    as.data.frame() |>
    tibble::rownames_to_column("variable") |>
    subset(grepl("^Ypred.*1\\]$", variable)) |> #only select the generated quantities
    dplyr::mutate(year = sort(unique(mod_data$year))) |> #merge generated quantity draws with year data (needs to be sorted to match `$year1`)
    tidyr::pivot_longer(-c(variable, year),
                 names_to = ".draw",
                 values_to = ".value")

  return(out)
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
