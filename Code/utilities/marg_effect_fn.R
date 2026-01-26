###########################################################################################
### Extract marginal effects function ###
###########################################################################################
#' @param model Model object
#' @param var_sd Vector of variable standard errors to unscale the effect sizes
#' @param ndraws Number of draws to populate the posterior.
#'

marg_fn <- function(model, var_sd, ndraws){

  expl_var <- gsub("b\\_", "",grep("mean\\_sst\\_br|std\\_catch|tot\\_duration",brms::variables(model), value = TRUE))

  resp <- model$formula$resp

  if(resp == "morphology"){
    morph_percent <- mean(model$data[[resp]])*0.01
  }else{
    morph_percent <- NA
  }

  marginaleffects::avg_comparisons(model,
                                   variables =  setNames(list(c(0, 1/var_sd[[expl_var]])), expl_var), #set upper comparison to match 1 unit (degree/fishing effort/day etc) rather than 1 SD
                                   ndraws = ndraws,
                                   re_formula = NULL) |>
    marginaleffects::get_draws() |>
    dplyr::mutate(resp = resp) |>
    dplyr::mutate(draw = dplyr::case_when(
      resp == "abundance" ~ (exp(draw) -1)*100,
      resp == "morphology" ~ draw / morph_percent,
      resp %in% c("behaviour", "breedingsuccess", "survival") ~ draw*100
    ))
}
