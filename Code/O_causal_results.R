############################################################################
#### Preamble ####
############################################################################

library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(scales)
library(ggdist)
library(brms)
library(marginaleffects)
library(rstan)
library(priorsense)

set.seed(333)

causal_files <- fs::dir_ls(path = "Results/models", glob = "*.RDS")

layout <- "
AAAAAAAABGGGGGGGGHMMM
AAAAAAAACGGGGGGGGIMMM
AAAAAAAADGGGGGGGGJMMM
AAAAAAAAEGGGGGGGGKMMM
AAAAAAAAFGGGGGGGGLMMM
" #plot layout for patchwork::

############################################################################
#### Extract SST ####
############################################################################

sst_info <- lapply(grep("sst", causal_files, value = TRUE),function(x){

  model_name <- gsub("Results/models/|\\.RDS", "", x)

  model_info <- strsplit(model_name,"_")[[1]]
  model <- readRDS(x)

  spp <- switch(model_info[3],
                atpu={"AtPu"},
                blki={"BlKi"}) #extract species information

  resp <- switch(model_info[1],
                 abun={"abundance"},
                 behav={"behaviour"},
                 bs={"breedingsuccess"},
                 morph={"morphology"},
                 surv={"survival"})  #extract response variable

  diags <- lapply(model, `[[`, "diagnostics") |>
    do.call("rbind", args = _)

  prior_sens <-  lapply(model, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(species = spp,
                  response = resp)

  lpd_point <- lapply(model,`[[`,"looic") |>
    do.call("cbind",arg = _)

  stacking_wts <- loo::stacking_weights(lpd_point) |> #prepare weight data for plotting
    as.data.frame() |>
    dplyr::mutate(lag = (1:dplyr::n()) - 1) |> #lags are indexed from 1 but actual lags start at 0
    dplyr::rename(weight = x) |>
    dplyr::mutate(
      weight = as.numeric(weight),
      label = ifelse(weight >= 0.1, lag, NA),
      species = spp,
      resp = resp
    )

  marg_effect <- lapply(model,`[[`,"marg_effect") |>
    lapply(function(l){
      q <- quantile(l[["draw"]], probs = c(0.05, 0.95))
      l |>
        # subset(draw > q[1] &
        #        draw < q[2]) |>
        dplyr::slice_sample(n = 5000)
    }) |>
    do.call("rbind",arg = _) |>
    dplyr::mutate(species = spp,
                  resp = resp) |>
    dplyr::left_join(
      stacking_wts |>
        #dplyr::filter(weight == max(weight), .by = c(species, resp)) |>
        dplyr::filter(weight >= 1/3, .by = c(species, resp)) |>
        dplyr::rename(opt_lag = lag),
      by = c("species", "resp"),
      relationship = "many-to-many"
    )

  rm(model)

  return(list("marginal_effect" = marg_effect,
              "weights" = stacking_wts,
              "diagnostics" = diags,
              "prior_sensitivity" = prior_sens))

})

diagnostics_sst <- lapply(sst_info, `[[`, "diagnostics") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames() #all diagnostics okay

prior_sensitivity_sst <- lapply(sst_info, `[[`, "prior_sensitivity") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames() #some warnings for morphology but priors are already wide

sst_weights <- lapply(sst_info, `[[`, "weights") |> #extract each lag weight
  do.call("rbind", args = _) |>
  tibble::remove_rownames() |>
  dplyr::mutate(resp = factor(
    resp,
    levels = c(
      "behaviour",
      "morphology",
      "breedingsuccess",
      "survival",
      "abundance"
    ),
    labels = c(
      "Foraging\neffort (%)",
      "Mass (g)",
      "Breeding\nsuccess (%)",
      "Survival\nrate (%)",
      "Population\nsize (%)"
    )
  )) |>
  dplyr::mutate(species = factor(
    species,
    levels = c("AtPu", "BlKi"),
    labels = c("Fratercula arctica", "Rissa tridactyla")
  )) |>
  dplyr::mutate(lag = factor(lag, levels = 0:6))

sst_marg <- lapply(sst_info, `[[`, "marginal_effect") |> #extract each lag's marginal effect
  do.call("rbind", args = _) |>
  tibble::remove_rownames() |>
  dplyr::mutate(lag = factor(lag, levels = 0:6)) |>
  dplyr::mutate(resp = factor(
    resp,
    levels = c(
      "behaviour",
      "morphology",
      "breedingsuccess",
      "survival",
      "abundance"
    ),
    labels = c(
      "Foraging\neffort (%)",
      "Mass (g)",
      "Breeding\nsuccess (%)",
      "Survival\nrate (%)",
      "Population\nsize (%)"
    )
  )) |>
  dplyr::mutate(species = factor(
    species,
    levels = c("AtPu", "BlKi"),
    labels = c("Fratercula arctica", "Rissa tridactyla")
  )) |>
  dplyr::mutate(driver = gsub("\\_lag[0-9]", "", term)) |>
  dplyr::mutate(dominant_lag = dplyr::if_else(lag == opt_lag, TRUE, FALSE)) |>
  dplyr::mutate(lag_fill = factor(dplyr::if_else(dominant_lag, opt_lag, NA), levels = levels(lag))) |>
  dplyr::mutate(yintercept = dplyr::if_else((any(draw>0) & any(draw<0)), 0, NA),.by = c(species,resp,driver)) #add zero line if both postive and negative values present

sst_coefs_atpu <- ggplot(
  sst_marg |>
    subset(
      grepl("mean_sst", driver) &
        species == "Fratercula arctica"
    ),
  aes(y = draw, x = lag, fill = lag_fill)
) +
  ggdist::stat_slabinterval(
    linewidth = 1,
    fatten_point = 1,
    normalize = "groups",
    scale = 0.75
  )  +
  geom_hline(aes(yintercept = yintercept), linetype = "dashed") +
  xlab("Lag (years)") +
  ylab("Response change to a 1°C increase\nof mean SST") +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(
    values = c(
      "#546087",
      "#4A67C7",
      "#C7C4B7",
      "#C7A54A",
      "#726950",
      "#3E4047",
      "#333027"
    ),
    limits = levels(sst_marg$lag_fill),
    na.value = "white",
    guide = NULL
  ) +
  scale_alpha_manual(values = c(0.5, 1), guide = NULL) +
  facet_grid(resp ~ species, scales = "free") +
  theme_classic(base_size = 14) +
  theme(
    strip.text.x = element_text(face = "bold.italic", size = 12),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.spacing = unit(2, "pt"),
    panel.background = element_rect(fill = 'grey90'),
    plot.margin = unit(c(0, 0, 0, 0), "points")
  )

insets_sst_atpu <- lapply(levels(unique(sst_weights$resp)), function(r) {
  ggplot(
    sst_weights |>
      subset(species == "Fratercula arctica" & resp == r) |>
      dplyr::mutate(label = dplyr::if_else(weight >= 0.1, lag, NA)) ,
    aes(x = 1, y = weight)
  ) +
    geom_bar(aes(fill = forcats::fct_rev(lag)),
             position = "stack",
             stat = "identity",
             width = 0.1) +
    geom_text(
      aes(label = label),
      col = "white",
      size = 3,
      fontface = "bold",
      position = position_stack(vjust = 0.5)
    ) +
    scale_fill_manual(values = rev(
      c(
        "#546087",
        "#4A67C7",
        "#C7C4B7",
        "#C7A54A",
        "#726950",
        "#3E4047",
        "#333027"
      )
    ),
    drop = FALSE,
    guide = NULL) +
    theme_void(base_size = 8) +
    theme(plot.margin = unit(c(1, 0, 0, 1), "points"))
})

sst_coefs_blki <- ggplot(
  sst_marg |>
    subset(
      grepl("mean_sst", driver) &
        species == "Rissa tridactyla"
    ),
  aes(y = draw, x = lag, fill = lag_fill)
) +
  ggdist::stat_slabinterval(
    linewidth = 1,
    fatten_point = 1,
    normalize = "groups",
    scale = 0.75
  )  +
  geom_hline(aes(yintercept = yintercept), linetype = "dashed") +
  xlab("Lag (years)") +
  ylab("") +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(
    values = c(
      "#546087",
      "#4A67C7",
      "#C7C4B7",
      "#C7A54A",
      "#726950",
      "#3E4047",
      "#333027"
    ),
    limits = levels(sst_marg$lag_fill),
    na.value = "white",
    guide = NULL
  ) +
  scale_alpha_manual(values = c(0.5, 1), guide = NULL) +
  facet_grid(resp ~ species, scales = "free") +
  theme_classic(base_size = 14) +
  theme(
    strip.text.x = element_text(face = "bold.italic", size = 12),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.spacing = unit(2, "pt"),
    panel.background = element_rect(fill = 'grey90'),
    plot.margin = unit(c(0, 0, 0, 0), "points")
  )

insets_sst_blki <- lapply(levels(unique(sst_weights$resp)), function(r) {
  ggplot(
    sst_weights |>
      subset(species == "Rissa tridactyla" & resp == r) |>
      dplyr::mutate(label = dplyr::if_else(weight >= 0.1, lag, NA)) ,
    aes(x = 1, y = weight)
  ) +
    geom_bar(aes(fill = forcats::fct_rev(lag)),
             position = "stack",
             stat = "identity",
             width = 0.1) +
    geom_text(
      aes(label = label),
      col = "white",
      size = 3,
      fontface = "bold",
      position = position_stack(vjust = 0.5)
    ) +
    scale_fill_manual(values = rev(
      c(
        "#546087",
        "#4A67C7",
        "#C7C4B7",
        "#C7A54A",
        "#726950",
        "#3E4047",
        "#333027"
      )
    ),
    drop = FALSE,
    guide = NULL) +
    theme_void(base_size = 8) +
    theme(plot.margin = unit(c(1, 0, 0, 1), "points"))
})

vars_sst <- ggplot(sst_weights |>
                     dplyr::distinct(resp),
                   aes(y = resp, x = 1, label = resp)) +
  geom_text(fontface = "bold", hjust = 0) +
  scale_y_discrete(limits = rev) +
  xlim(1, 1.1) +
  theme_void() +
  theme(plot.margin = unit(c(0, 0, 0, 0), "points"))

ggsave(
  sst_coefs_atpu +
    insets_sst_atpu[[1]]  + insets_sst_atpu[[2]]  + insets_sst_atpu[[3]]  + insets_sst_atpu[[4]]  + insets_sst_atpu[[5]]  +
    sst_coefs_blki +
    insets_sst_blki[[1]]  + insets_sst_blki[[2]]  + insets_sst_blki[[3]]  + insets_sst_blki[[4]]  + insets_sst_blki[[5]]  +
    vars_sst +
    patchwork::plot_layout(design = layout),
  filename = "Results/figures/Figure2.png",
  width = 8,
  height = 8,
  dpi = 300
)

############################################################################
#### Extract fishing pressure ####
############################################################################

fish_info <- lapply(grep("fish", causal_files, value = TRUE),function(x){

  model_name <- gsub("Results/models/|\\.RDS", "", x)
  model_info <- strsplit(model_name,"_")[[1]]
  model <- readRDS(x)

  spp <- switch(model_info[3],
                atpu={"AtPu"},
                blki={"BlKi"}) #extract species information

  resp <- switch(model_info[1],
                 abun={"abundance"},
                 behav={"behaviour"},
                 bs={"breedingsuccess"},
                 morph={"morphology"},
                 surv={"survival"})  #extract response variable

  diags <- lapply(model, `[[`, "diagnostics") |>
    do.call("rbind", args = _)

  prior_sens <-  lapply(model, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(species = spp,
                  response = resp)

  lpd_point <- lapply(model,`[[`,"looic") |>
    do.call("cbind",arg = _)

  stacking_wts <- loo::stacking_weights(lpd_point) |> #prepare weight data for plotting
    as.data.frame() |>
    dplyr::mutate(lag = (1:dplyr::n()) - 1) |> #lags are indexed from 1 but actual lags start at 0
    dplyr::rename(weight = x) |>
    dplyr::mutate(
      weight = as.numeric(weight),
      label = ifelse(weight >= 0.1, lag, NA),
      species = spp,
      resp = resp
    )

  marg_effect <- lapply(model,`[[`,"marg_effect") |>
    lapply(function(l){
      q <- quantile(l[["draw"]], probs = c(0.05, 0.95))
      l |>
        # subset(draw > q[1] &
        #        draw < q[2]) |>
        dplyr::slice_sample(n = 5000)
    }) |>
    do.call("rbind",arg = _) |>
    dplyr::mutate(species = spp,
                  resp = resp) |>
    dplyr::left_join(
      stacking_wts |>
        #dplyr::filter(weight == max(weight), .by = c(species, resp)) |>
        dplyr::filter(weight >= 1/3, .by = c(species, resp)) |>
        dplyr::rename(opt_lag = lag),
      by = c("species", "resp"),
      relationship = "many-to-many"
    )

  rm(model)

  return(list("marginal_effect" = marg_effect,
              "weights" = stacking_wts,
              "diagnostics" = diags,
              "prior_sensitivity" = prior_sens))

})

diagnostics_fish <- lapply(fish_info, `[[`, "diagnostics") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames()

prior_sensitivity_fish <- lapply(fish_info, `[[`, "prior_sensitivity") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames()

fish_weights <- lapply(fish_info, `[[`, "weights") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames() |>
  dplyr::mutate(resp = factor(
    resp,
    levels = c(
      "behaviour",
      "morphology",
      "breedingsuccess",
      "survival",
      "abundance"
    ),
    labels = c(
      "Foraging\neffort (%)",
      "Mass (g)",
      "Breeding\nsuccess (%)",
      "Survival\nrate (%)",
      "Population\nsize (%)"
    )
  )) |>
  dplyr::mutate(species = factor(
    species,
    levels = c("AtPu", "BlKi"),
    labels = c("Fratercula arctica", "Rissa tridactyla")
  )) |>
  dplyr::mutate(lag = factor(lag, levels = 0:6))

fish_marg <- lapply(fish_info, `[[`, "marginal_effect") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames() |>
  dplyr::mutate(lag = factor(lag, levels = 0:6)) |>
  dplyr::mutate(resp = factor(
    resp,
    levels = c(
      "behaviour",
      "morphology",
      "breedingsuccess",
      "survival",
      "abundance"
    ),
    labels = c(
      "Foraging\neffort (%)",
      "Mass (g)",
      "Breeding\nsuccess (%)",
      "Survival\nrate (%)",
      "Population\nsize (%)"
    )
  )) |>
  dplyr::mutate(species = factor(
    species,
    levels = c("AtPu", "BlKi"),
    labels = c("Fratercula arctica", "Rissa tridactyla")
  )) |>
  dplyr::mutate(driver = gsub("\\_lag[0-9]", "", term)) |>
  dplyr::mutate(dominant_lag = dplyr::if_else(lag == opt_lag, TRUE, FALSE)) |>
  dplyr::mutate(lag_fill = factor(dplyr::if_else(dominant_lag, opt_lag, NA), levels = levels(lag))) |>
  dplyr::mutate(yintercept = dplyr::if_else((any(draw>0) & any(draw<0)), 0, NA),.by = c(species,resp,driver)) #add zero line if both postive and negative values present

fish_coefs_atpu <- ggplot(
  fish_marg |>
    subset(
      grepl("std_catch", driver) &
        species == "Fratercula arctica"
    ),
  aes(y = draw, x = lag, fill = lag_fill)
) +
  ggdist::stat_slabinterval(
    linewidth = 1,
    fatten_point = 1,
    normalize = "groups",
    scale = 0.75
  )  +
  geom_hline(aes(yintercept = yintercept), linetype = "dashed") +
  xlab("Lag (years)") +
  ylab("Response change to a 1 unit increase\nof log(standardised fishing pressure)") +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3),) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(
    values =  c(
      "#546087",
      "#4A67C7",
      "#C7C4B7",
      "#C7A54A",
      "#726950",
      "#3E4047",
      "#333027"
    ),
    limits = levels(fish_marg$lag_fill),
    na.value = "white",
    guide = NULL
  ) +
  scale_alpha_manual(values = c(0.5, 1), guide = NULL) +
  facet_grid(resp ~ species, scales = "free") +
  theme_classic(base_size = 14) +
  theme(
    strip.text.x = element_text(face = "bold.italic", size = 12),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.spacing = unit(2, "pt"),
    panel.background = element_rect(fill = 'grey90'),
    plot.margin = unit(c(0, 0, 0, 0), "points")
  )

insets_fish_atpu <- lapply(levels(unique(fish_weights$resp)), function(r) {
  ggplot(
    fish_weights |>
      subset(species == "Fratercula arctica" & resp == r) |>
      dplyr::mutate(label = dplyr::if_else(weight >= 0.1, lag, NA)) ,
    aes(x = 1, y = weight)
  ) +
    geom_bar(aes(fill = forcats::fct_rev(lag)),
             position = "stack",
             stat = "identity",
             width = 0.1) +
    geom_text(
      aes(label = label),
      col = "white",
      size = 3,
      fontface = "bold",
      position = position_stack(vjust = 0.5)
    ) +
    scale_fill_manual(values = rev(
      c(
        "#546087",
        "#4A67C7",
        "#C7C4B7",
        "#C7A54A",
        "#726950",
        "#3E4047",
        "#333027"
      )
    ),
    drop = FALSE,
    guide = NULL) +
    theme_void(base_size = 8) +
    theme(plot.margin = unit(c(1, 0, 0, 1), "points"))
})

fish_coefs_blki <- ggplot(
  fish_marg |>
    subset(
      grepl("std_catch", driver) &
        species == "Rissa tridactyla"
    ),
  aes(y = draw, x = lag, fill = lag_fill)
) +
  ggdist::stat_slabinterval(
    linewidth = 1,
    fatten_point = 1,
    normalize = "groups",
    scale = 0.75
  )  +
  geom_hline(aes(yintercept = yintercept), linetype = "dashed") +
  xlab("Lag (years)") +
  ylab("") +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(
    values =  c(
      "#546087",
      "#4A67C7",
      "#C7C4B7",
      "#C7A54A",
      "#726950",
      "#3E4047",
      "#333027"
    ),
    limits = levels(fish_marg$lag_fill),
    na.value = "white",
    guide = NULL
  ) +
  scale_alpha_manual(values = c(0.5, 1), guide = NULL) +
  facet_grid(resp ~ species, scales = "free") +
  theme_classic(base_size = 14) +
  theme(
    strip.text.x = element_text(face = "bold.italic", size = 12),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.spacing = unit(2, "pt"),
    panel.background = element_rect(fill = 'grey90'),
    plot.margin = unit(c(0, 0, 0, 0), "points")
  )

insets_fish_blki <- lapply(levels(unique(fish_weights$resp)), function(r) {
  ggplot(
    fish_weights |>
      subset(species == "Rissa tridactyla" & resp == r) |>
      dplyr::mutate(label = dplyr::if_else(weight >= 0.1, lag, NA)) ,
    aes(x = 1, y = weight)
  ) +
    geom_bar(aes(fill = forcats::fct_rev(lag)),
             position = "stack",
             stat = "identity",
             width = 0.1) +
    geom_text(
      aes(label = label),
      col = "white",
      size = 3,
      fontface = "bold",
      position = position_stack(vjust = 0.5)
    ) +
    scale_fill_manual(values = rev(
      c(
        "#546087",
        "#4A67C7",
        "#C7C4B7",
        "#C7A54A",
        "#726950",
        "#3E4047",
        "#333027"
      )
    ),
    drop = FALSE,
    guide = NULL) +
    theme_void(base_size = 8) +
    theme(plot.margin = unit(c(1, 0, 0, 1), "points"))
})

vars_fish <- ggplot(fish_weights |>
                      dplyr::distinct(resp),
                    aes(y = resp, x = 1, label = resp)) +
  geom_text(fontface = "bold", hjust = 0) +
  scale_y_discrete(limits = rev) +
  xlim(1, 1.1) +
  theme_void() +
  theme(plot.margin = unit(c(0, 0, 0, 0), "points"))

ggsave(
  fish_coefs_atpu +
    insets_fish_atpu[[1]]  + insets_fish_atpu[[2]]  + insets_fish_atpu[[3]]  + insets_fish_atpu[[4]]  + insets_fish_atpu[[5]]  +
    fish_coefs_blki +
    insets_fish_blki[[1]]  + insets_fish_blki[[2]]  + insets_fish_blki[[3]]  + insets_fish_blki[[4]]  + insets_fish_blki[[5]]  +
    vars_fish +
    patchwork::plot_layout(design = layout),
  filename = "Results/figures/Figure3.png",
  width = 8,
  height = 8,
  dpi = 300
)

############################################################################
#### Extract storm effect ####
############################################################################

storm_layout <- "
AAAAAAAABDDDDDDDDHMMM
AAAAAAAACDDDDDDDDIMMM
"

storm_info <- lapply(grep("storm", causal_files, value = TRUE),function(x){

  model_name <- gsub("Results/models/|\\.RDS", "", x)

  model_info <- strsplit(model_name,"_")[[1]]
  model <- readRDS(x)

  spp <- switch(model_info[3],
                atpu={"AtPu"},
                blki={"BlKi"}) #extract species information

  resp <- switch(model_info[1],
                 abun={"abundance"},
                 behav={"behaviour"},
                 bs={"breedingsuccess"},
                 morph={"morphology"},
                 surv={"survival"})  #extract response variable

  diags <- lapply(model, `[[`, "diagnostics") |>
    do.call("rbind", args = _)

  prior_sens <-  lapply(model, `[[`, "prior_sens") |>
    do.call("rbind", args = _) |>
    dplyr::mutate(species = spp,
                  response = resp)

  lpd_point <- lapply(model,`[[`,"looic") |>
    do.call("cbind",arg = _)

  stacking_wts <- loo::stacking_weights(lpd_point) |> #prepare weight data for plotting
    as.data.frame() |>
    dplyr::mutate(lag = (1:dplyr::n()) - 1) |> #lags are indexed from 1 but actual lags start at 0
    dplyr::rename(weight = x) |>
    dplyr::mutate(
      weight = as.numeric(weight),
      label = ifelse(weight >= 0.1, lag, NA),
      species = spp,
      resp = resp
    )

  marg_effect <- lapply(model,`[[`,"marg_effect") |>
    lapply(function(l){
      q <- quantile(l[["draw"]], probs = c(0.05, 0.95))
      l |>
        # subset(draw > q[1] &
        #        draw < q[2]) |>
        dplyr::slice_sample(n = 5000)
    }) |>
    do.call("rbind",arg = _) |>
    dplyr::mutate(species = spp,
                  resp = resp) |>
    dplyr::left_join(
      stacking_wts |>
        #dplyr::filter(weight == max(weight), .by = c(species, resp)) |>
        dplyr::filter(weight >= 1/3, .by = c(species, resp)) |>
        dplyr::rename(opt_lag = lag),
      by = c("species", "resp"),
      relationship = "many-to-many"
    )

  rm(model)

  return(list("marginal_effect" = marg_effect,
              "weights" = stacking_wts,
              "diagnostics" = diags,
              "prior_sensitivity" = prior_sens))

})

diagnostics_storm <- lapply(storm_info, `[[`, "diagnostics") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames()

prior_sensitivity_storm <- lapply(storm_info, `[[`, "prior_sensitivity") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames()

storm_weights <- lapply(storm_info, `[[`, "weights") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames() |>
  dplyr::mutate(resp = factor(
    resp,
    levels = c(
      "behaviour",
      "morphology",
      "breedingsuccess",
      "survival",
      "abundance"
    ),
    labels = c(
      "Foraging\neffort (%)",
      "Mass (g)",
      "Breeding\nsuccess (%)",
      "Survival\nrate (%)",
      "Population\nsize (%)"
    )
  )) |>
  dplyr::mutate(species = factor(
    species,
    levels = c("AtPu", "BlKi"),
    labels = c("Fratercula arctica", "Rissa tridactyla")
  )) |>
  dplyr::mutate(lag = factor(lag, levels = 0:6))

storm_marg <- lapply(storm_info, `[[`, "marginal_effect") |>
  do.call("rbind", args = _) |>
  tibble::remove_rownames() |>
  dplyr::mutate(lag = factor(lag, levels = 0:6)) |>
  dplyr::mutate(resp = factor(
    resp,
    levels = c(
      "behaviour",
      "morphology",
      "breedingsuccess",
      "survival",
      "abundance"
    ),
    labels = c(
      "Foraging\neffort (%)",
      "Mass (g)",
      "Breeding\nsuccess (%)",
      "Survival\nrate (%)",
      "Population\nsize (%)"
    )
  )) |>
  dplyr::mutate(species = factor(
    species,
    levels = c("AtPu", "BlKi"),
    labels = c("Fratercula arctica", "Rissa tridactyla")
  )) |>
  dplyr::mutate(driver = gsub("\\_lag[0-9]", "", term)) |>
  dplyr::mutate(dominant_lag = dplyr::if_else(lag == opt_lag, TRUE, FALSE)) |>
  dplyr::mutate(lag_fill = factor(dplyr::if_else(dominant_lag, opt_lag, NA), levels = levels(lag))) |>
  dplyr::mutate(yintercept = dplyr::if_else((any(draw>0) & any(draw<0)), 0, NA),.by = c(species,resp,driver)) #add zero line if both postive and negative values present

storm_coefs_atpu <- ggplot(
  storm_marg |>
    subset(
      grepl("tot_duration", driver) &
        species == "Fratercula arctica"
    ),
  aes(y = draw, x = lag, fill = lag_fill)
) +
  ggdist::stat_slabinterval(
    linewidth = 1,
    fatten_point = 1,
    normalize = "groups",
    scale = 0.75
  )  +
  geom_hline(aes(yintercept = yintercept), linetype = "dashed") +
  xlab("Lag (years)") +
  ylab("Response change to a 1 day increase\nof winter storm duration") +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3),) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(
    values =  c(
      "#546087",
      "#4A67C7",
      "#C7C4B7",
      "#C7A54A",
      "#726950",
      "#3E4047",
      "#333027"
    ),
    limits = levels(storm_marg$lag_fill),
    na.value = "white",
    guide = NULL
  ) +
  scale_alpha_manual(values = c(0.5, 1), guide = NULL) +
  facet_grid(resp ~ species, scales = "free") +
  theme_classic(base_size = 14) +
  theme(
    strip.text.x = element_text(face = "bold.italic", size = 12),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.spacing = unit(2, "pt"),
    panel.background = element_rect(fill = 'grey90'),
    plot.margin = unit(c(0, 0, 0, 0), "points")
  )

insets_storm_atpu <- lapply(unique(storm_weights$resp), function(r) {
  ggplot(
    storm_weights |>
      subset(species == "Fratercula arctica" & resp == r) |>
      dplyr::mutate(label = dplyr::if_else(weight >= 0.1, lag, NA)) ,
    aes(x = 1, y = weight)
  ) +
    geom_bar(aes(fill = forcats::fct_rev(lag)),
             position = "stack",
             stat = "identity",
             width = 0.1) +
    geom_text(
      aes(label = label),
      col = "white",
      size = 3,
      fontface = "bold",
      position = position_stack(vjust = 0.5)
    ) +
    scale_fill_manual(values = rev(
      c(
        "#546087",
        "#4A67C7",
        "#C7C4B7",
        "#C7A54A",
        "#726950",
        "#3E4047",
        "#333027"
      )
    ),
    drop = FALSE,
    guide = NULL) +
    theme_void(base_size = 8) +
    theme(plot.margin = unit(c(1, 0, 0, 1), "points"))
})

storm_coefs_blki <- ggplot(
  storm_marg |>
    subset(
      grepl("tot_duration", driver) &
        species == "Rissa tridactyla"
    ),
  aes(y = draw, x = lag, fill = lag_fill)
) +
  ggdist::stat_slabinterval(
    linewidth = 1,
    fatten_point = 1,
    normalize = "groups",
    scale = 0.75
  )  +
  geom_hline(aes(yintercept = yintercept), linetype = "dashed") +
  xlab("Lag (years)") +
  ylab("") +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(
    values =  c(
      "#546087",
      "#4A67C7",
      "#C7C4B7",
      "#C7A54A",
      "#726950",
      "#3E4047",
      "#333027"
    ),
    limits = levels(storm_marg$lag_fill),
    na.value = "white",
    guide = NULL
  ) +
  scale_alpha_manual(values = c(0.5, 1), guide = NULL) +
  facet_grid(resp ~ species, scales = "free") +
  theme_classic(base_size = 14) +
  theme(
    strip.text.x = element_text(face = "bold.italic", size = 12),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.spacing = unit(2, "pt"),
    panel.background = element_rect(fill = 'grey90'),
    plot.margin = unit(c(0, 0, 0, 0), "points")
  )

insets_storm_blki <- lapply(unique(storm_weights$resp), function(r) {
  ggplot(
    storm_weights |>
      subset(species == "Rissa tridactyla" & resp == r) |>
      dplyr::mutate(label = dplyr::if_else(weight >= 0.1, lag, NA)) ,
    aes(x = 1, y = weight)
  ) +
    geom_bar(aes(fill = forcats::fct_rev(lag)),
             position = "stack",
             stat = "identity",
             width = 0.1) +
    geom_text(
      aes(label = label),
      col = "white",
      size = 3,
      fontface = "bold",
      position = position_stack(vjust = 0.5)
    ) +
    scale_fill_manual(values = rev(
      c(
        "#546087",
        "#4A67C7",
        "#C7C4B7",
        "#C7A54A",
        "#726950",
        "#3E4047",
        "#333027"
      )
    ),
    drop = FALSE,
    guide = NULL) +
    theme_void(base_size = 8) +
    theme(plot.margin = unit(c(1, 0, 0, 1), "points"))
})

vars_storm <- ggplot(storm_weights |>
                       dplyr::distinct(resp),
                     aes(y = resp, x = 1, label = resp)) +
  geom_text(fontface = "bold", hjust = 0) +
  scale_y_discrete(limits = rev) +
  xlim(1, 1.1) +
  theme_void() +
  theme(plot.margin = unit(c(0, 0, 0, 0), "points"))

ggsave(
  storm_coefs_atpu +
    insets_storm_atpu[[2]]  + insets_storm_atpu[[1]]  +
    storm_coefs_blki +
    insets_storm_blki[[2]]  + insets_storm_blki[[1]]  +
    vars_storm +
    patchwork::plot_layout(design = storm_layout) ,
  filename = "Results/figures/Figure4.png",
  width = 8,
  height = 4,
  dpi = 300
)
