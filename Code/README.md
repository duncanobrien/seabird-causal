# seabird-causal Code

## Recommended code workflow and script overview

1.  [*A_kernels_extract.R*](A_kernels_extract.R) - from light logger data, estimate the position of birds during the breeding and non-breeding seasons. Using these positions, 'core areas' are estimated for each population (the 50th percentile contours) which are taken forward to estimate stressor values.

2.  [*B_download_environmentals.R*](B_download_environmentals.R) - download air temperature, precipitation and wind speed data from ERA5 (https://doi.org/10.24381/cds.4991cf48).

3.  [*C_sst_extract.R*](C_sst_extract.R) - using OISST data (https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/), extracts mean and variation in sea surface temperature for a given 'core area' polygon over the date range of bird data.

4.  [*D_airtemp_extract.R*](D_airtemp_extract.R) - using ERA5 data, extracts mean air temperature at the colony coordinates over the date range of bird data.

5.  [*E_precipitation_extract.R*](E_precipitation_extract.R) - using ERA5 data, extracts total precipitation at the colony coordinates over the date range of bird data.

6.  [*F_wind_speed_extract.R*](F_wind_speed_extract.R) - using ERA5 data, extracts mean wind speed for a given 'core area' polygon over the date range of bird data.

7.  [*G_match_fisheries.R*](G_match_fisheries.R) - from colony kernels and Norwegian fishery zones, intersect polygons and extract catches from the same geographical areas as colony foraging areas.

8.  [*H_gls_classification.R*](H_gls_classification.R) - from light and immersion logger data, estimate the proportion of time birds spend performing certain behaviours (in flight, foraging, resting, at colony).

9.  [*I_clean_data.R*](I_clean_data.R) - data loading and cleaning. Involves changing of variable names to be consistent across research sites and data scaling (mm to cm etc).

6.  [*J_interpolation_ss.R*](J_interpolation_ss.R) - from the [cleaned](I_clean_data.R) data, perform time series interpolation sensitivity testing to identify the capability of state-space models to estimate artificially corrupted time series. Maximum error ≈ 0.25 breeding success and ≈ 50 abundance. Uses the Stan code (e.g. `uni_ss*noncentered.stan`) provided in the parameterised model [folder](https://github.com/duncanobrien/seabird-causal/tree/master/Data/parameterised_models).

7.  [*K_generate_monte_carlo.R*](K_generate_monte_carlo.R) - an extension upon [*J_interpolation_ss.R*](J_interpolation_ss.R) which aims to perform Monte Carlo sensitivity analysis on modelled data and propagate error throughout the workflow. Steps include: a) fit individual level models to estimate population level data (i.e morphology, breeding success, behaviour), b) taking the output of a, or raw time series, fit univariate state-space models to interpolate missing timepoints. Uses Stan code provided in the parameterised model [folder](https://github.com/duncanobrien/seabird-causal/tree/master/Data/parameterised_models).

9.  [*L_fuse_monte_carlo.R*](L_fuse_monte_carlo.R) - using the replicates generated in [*K_generate_monte_carlo.R*](K_generate_monte_carlo.R) fuse posteriors across averaging and interpolation models in to single posterior per population and year. Output is [*fused_timeline_data.RDS*](https://github.com/duncanobrien/seabird-causal/tree/master/Data/fused_timeline_data.RDS)

10.  [*M_dag.R*](M_dag.R) - visualisation of the global directed acyclic graph (DAG) and how the adjustment set varies depending on the question.

11.  [*N_multiple_causal.R*](N_multiple_causal.R) - fit lagged causal panels models to the Monte Carlo'ed dataset and combine model estimates in to an appropriately uncertain prediction of the effects of SST, fishing effort and storm duration.

12.  [*O_causal_results.R*](O_causal_results.R) - extract average treatment effect estimates.

## Supporting functions

The [utilities folder](https://github.com/duncanobrien/seabird-causal/tree/master/Code/utilities) contains supporting functions used in the primary workflow scripts.
