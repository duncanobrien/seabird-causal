data {
  int<lower=0> N_obs; //number of non-missing data points
  int<lower=0> N_mis; //number of missing data points
  array[N_obs] int<lower=1, upper=N_obs + N_mis> ii_obs; //indices of non-missing data points
  array[N_mis] int<lower=1, upper=N_obs + N_mis> ii_mis; //indices of missing data points
  array[N_obs] real y_obs; //observed values
}

transformed data {
  int<lower=0> N = N_obs + N_mis; //total timeseries length
}

parameters {
  real mu; //drift term (i.e. trend)
  real<lower=0> sd_proc; //variance of process equation (originally had upper limit of 1)
  real<lower=0> sd_obs; //variance of observation equation
  array[N_mis] real y_mis; //vector of missing datapoints to estimate
  real x0; //initial state
  //vector[N] pro_dev;
  vector[N-1] z_pro_dev; //non-centered parameterisation term
}

transformed parameters {
  array[N] real y; //combined y_obs and y_mis vector
  y[ii_obs] = y_obs; //label y indices as missing or non-missing
  y[ii_mis] = y_mis;

  vector[N-1] pro_dev; //process equation error term
  pro_dev = z_pro_dev * sd_proc; //non-centered parameterisation of pro_dev

  vector[N] x = rep_vector(0.0,N); //process vector

  x[1] = x0; //initialise process vector

  for(i in 2:N) {
    x[i] = x[i-1] + mu + pro_dev[i-1]; //estimate current state given history, drift and error
  }
}

model {
  x0 ~ normal(y[1], 1);
  mu ~ normal(0, 1);
  sd_proc ~ inv_gamma(6,6); //precise prior to keep sampler off zero

  sd_obs ~ inv_gamma(6,6);

  z_pro_dev ~ std_normal();

  //for(i in 1:N){
   // y[i] ~ normal(x[i], sd_obs); //estimate missing and non-missing data from process equation and observation error
  //}

  y ~ normal(x, sd_obs); //estimate missing and non-missing data from process equation and observation error
}
