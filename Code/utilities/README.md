# Utility functions

## Script descriptions

1. [*mc_dist_mod.R*](mc_dist_mod.R) - from individuals' light logger data, fit Stan models to estimate the average migration distance per year and interpolate missing timepoints using univariate state space models in a Monte Carlo framework. This involves randomly sampling from the distribution of modelled distances, interpolating with a state space model, creating permutations for the model uncertainty, and repeated n times. Called by [*K_generate_monte_carlo.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/K_generate_monte_carlo.R).

2. [*mc_behav_mod.R*](mc_behav_mod.R) - from individuals' light logger data, fit Stan models to estimate the proportion of time spent foraging and interpolate missing timepoints using univariate state space models in a Monte Carlo framework. This involves randomly sampling from the distribution of modelled distances, interpolating with a state space model, creating permutations for the model uncertainty, and repeated n times. Called by [*K_generate_monte_carlo.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/K_generate_monte_carlo.R).

3. [*mc_mass_mod.R*](mc_mass_mod.R) - from individuals' weight, size and sex data, fit Stan models to estimate average population weights per year and interpolate missing timepoints using univariate state space models in a Monte Carlo framework. This involves randomly sampling from the distribution of modelled weights, interpolating with a state space model, creating permutations for the model uncertainty, and repeated n times. Called by [*K_generate_monte_carlo.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/K_generate_monte_carlo.R).

4. [*mc_surv_mod.R*](mc_surv_mod.R) - from individuals' mark-recapture data, fit Stan models to estimate average survival probability per year and interpolate missing timepoints using univariate state space models in a Monte Carlo framework. This involves randomly sampling from the distribution of modelled survivals, interpolating with a state space model, creating permutations for the model uncertainty, and repeated n times. Called by [*K_generate_monte_carlo.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/K_generate_monte_carlo.R).

5. [*mc_interp.R*](mc_interp.R) - from time series data with missing years, interpolates using a state space model, creating permutations for model uncertainty. Called by [*K_generate_monte_carlo.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/K_generate_monte_carlo.R).

6. [*fuse_posteriors.R*](fuse_posteriors.R) - from Monte Carlo simulations created by `mc_*` functions, fuses posteriors from each simulations to draw error propagated time series. Called by [*L_fuse_monte_carlo.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/L_fuse_monte_carlo.R).

7. [*marg_effect_fn.R*](marg_effect_fn.R) - estimates the average treatment effect of increasing the driving variable by 1 degree/1 fishing magnitude/1 day. Called by [*N_multiple_causal.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/N_multiple_causal.R).

8. [*marg_curve_fn.R*](marg_curve_fn.R) - estimates the predicted response curve of each variable to the range of driver values experiences. Called by [*N_multiple_causal.R*](https://github.com/duncanobrien/seabird-causal/tree/master/Code/N_multiple_causal.R).
