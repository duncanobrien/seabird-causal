###########################################################################################
### jointmod_surivial function ###
###########################################################################################
#' @param rawdata Dataframe containing `species`, `colony`, `year` & `cmr`.
#' @param iter The total number of iterations to run per chain.
#' @param warmup The number of warmup iterations to run per chain. By default if half `iter`.
#' @param chains The number of Markov chains to run.
#' @param thin The period between saved samples.
#' @param cores Number of parallelised cores.
#' @param adapt_delta The adaptation target acceptance statistic.
#' @param max_treedepth The maximum allowed tree depth for the NUTS engine.
#' @param step_size The initial step size for the discrete approximation to continuous Hamiltonian dynamics.
#' @param show_messages

jointmod_survival <- function(rawdata,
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

  mod_data <- rawdata |>
    dplyr::arrange(year) |>
    tidyr::pivot_wider(id_cols = c(id,colony,species),names_from = year,values_from = cmr) |>
    dplyr::select(-c(id,colony,species)) |>
    as.matrix()

  TrapD <- mod_data
  for (i in 1:dim(mod_data)[1]){
    for(r in 1:(dim(mod_data)[2]-1)){
      if (TrapD[i,r]==1){TrapD[i,r+1] <-2}
    }
  }
  TrapD[TrapD == 0] <- 1

  if (is.null(warmup)) {
    warmup <- floor(iter / 2)
  }

  model <- cmdstanr::cmdstan_model("Data/parameterised_models/stan_survival_trap.stan")

  fit <- model$sample(
    data = list(
      nind_modS = NROW(mod_data),
      n_occasions_modS = NCOL(mod_data),
      m_modS = TrapD[,-NCOL(TrapD)],
      y_modS = mod_data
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
    ...
  )

  out <- t(fit$draws(format = "matrix",variables = "phi_ann")) |> #extract draws from fit object
    as.data.frame() |>
    tibble::rownames_to_column("variable") |>
    dplyr::mutate(year = sort(unique(rawdata$year))[-1]) |> #merge generated quantity draws with year data. Drop first year as is survival between years
    tidyr::pivot_longer(-c(variable, year),
                        names_to = ".draw",
                        values_to = ".value")

  return(out)
}
