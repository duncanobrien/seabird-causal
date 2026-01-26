###########################################################################################
### Extract marginal curves function ###
###########################################################################################
#' @param model Model object
#' @param var_sd Vector of variable standard errors to unscale the effect sizes
#' @param ndraws Number of draws to populate the posterior.
#'

marg_curve_fn <- function(model, var_sd, ndraws){
  expl_var <- gsub("b\\_", "",grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(model), value = TRUE))

  resp <- model$formula$resp

  newdata <- seq(min(model$data[[expl_var]]), max(model$data[[expl_var]]), length.out = 100)

  marginaleffects::avg_predictions(model,
                                   variables = setNames(list(newdata), expl_var), #set upper comparison to match 1 unit (degree/fishing effort/day etc) rather than 1 SD
                                   ndraws = ndraws,
                                   re_formula = NULL) |>
    marginaleffects::get_draws() |>
    dplyr::mutate(resp = resp) |>
    dplyr::rename(.variable = dplyr::all_of(expl_var)) |>
    dplyr::mutate(.variable = .variable/var_sd[[expl_var]])
}
