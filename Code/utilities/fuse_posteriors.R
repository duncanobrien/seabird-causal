###########################################################################################
### fuse_posteriors function ###
###########################################################################################
#' @param post_ls List of monte_carlo draws created by an `mc_*` function.
#' @param ndraws. Numeric. Number of draws to take from the fused posterior.
#' @param n.cores Numeric. Numbers of cores for parallelisation.

fuse_posteriors <- function(post_ls,
                            ndraws = NULL,
                            n.cores = 4) {
  #dim_ls <- dim(post_ls)[2]
  #dim_ls <- ifelse(is.null(dim_ls),0,dim_ls) #if dimensions of post_ls is NULL, set to 0

  if (is.data.frame(post_ls) & all(!grepl("^draw",colnames(post_ls)))) {
    return(post_ls) #if no modelling took place, return the raw time series
  }

  if (is.data.frame(post_ls) & any(grepl("^draw",colnames(post_ls)))) { #if only interpolation/modelling took place, return the draws
    if (is.null(ndraws)) {
      year_ls <- post_ls |>
        (\(x) { names(x) <- c("year",paste0("draw_",1:NCOL(x))); x })()
    } else{
      year_ls <- data.frame(year = post_ls$year, post_ls[, sample(grep("year", colnames(post_ls), invert = TRUE),
                                                                  size = ndraws,
                                                                  replace = FALSE)]) |>
        (\(x) { names(x) <- c("year",paste0("draw_",1:ndraws)); x })()
    }

    # post_mean <-  apply(year_ls[, -1], 1, mean) #generate summary statistics
    # post_sd <-  apply(year_ls[, -1], 1, sd)
    #
    # out <- year_ls |>
    #   dplyr::group_by(year) |>
    #   tidyr::pivot_longer(-year, names_to = ".draw", values_to = ".value") |>
    #   ggdist::median_qi(.width = c(.95), .exclude = c(".draw")) |>
    #   dplyr::ungroup() |>
    #   dplyr::mutate(mean = post_mean, sd = post_sd)

  } else{ #when both modelling and interpolation took place, fuse the posteriors
    cl <- parallel::makeCluster(n.cores)
    doParallel::registerDoParallel(cl)

    clean_ls <- foreach::foreach(x = post_ls) %dopar% {
      split(x[, grep("year", colnames(x), invert = TRUE)], x$year) #split the monte_carlo posteriors in to years
    }

    parallel::stopCluster(cl)

    # clean_ls <- lapply(post_ls,function(x){
    #   split(x[, grep("year",colnames(x), invert = TRUE)],x$year)
    # })

    year_ls <- lapply(names(clean_ls[[1]]), function(year) {
      all_draws <- lapply(clean_ls, `[[`, year) |>
        do.call("cbind", args = _) |>
        unlist() #fuse posteriors by year

      if (is.null(ndraws)) { #extract draws per year
        return(all_draws)
      } else{
        return(sample(all_draws, size = ndraws, replace = FALSE))
      }

    }) |>
      do.call("rbind",args = _) |>
      as.data.frame() |>
      (\(x) { names(x) <- paste0("draw_",1:NCOL(x)); x })() |> #rename draws
      dplyr::mutate("year" = as.numeric(names(clean_ls[[1]]))) |>
      dplyr::relocate(year,.before = 1)

    # post_mean <-  apply(year_ls[, -1], 1, mean)
    # post_sd <-  apply(year_ls[, -1], 1, sd)
    #
    # out <- year_ls |>
    #   dplyr::group_by(year) |>
    #   tidyr::pivot_longer(-year, names_to = ".draw", values_to = ".value") |>
    #   ggdist::median_qi(.width = c(.95), .exclude = c(".draw")) |>
    #   dplyr::ungroup() |>
    #   dplyr::mutate(mean = post_mean, sd = post_sd)

#     out <- lapply(seq_along(year_ls), function(year) {
#       post_mean <- mean(year_ls[[year]])
#       post_sd <- sd(year_ls[[year]])
#       year_ls[[year]] |>
#         ggdist::median_qi(.width = c(.95), .exclude = c(".draw")) |>
#         dplyr::mutate(mean = post_mean,
#                       sd = post_sd,
#                       year = names(year_ls)[year])
#     }) |>
#       do.call("rbind", args = _)
  }

  #return(out)
  return(year_ls)
  #return(list("draws" = year_ls, "summary" = out))

}
