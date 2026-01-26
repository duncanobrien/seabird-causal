data {
  int<lower=0> N_obs; //number of non-missing data points
  int<lower=0> N_mis; //number of missing data points
  array[N_obs] int<lower=1, upper=N_obs + N_mis> ii_obs; //indices of non-missing data points
  array[N_mis] int<lower=1, upper=N_obs + N_mis> ii_mis; //indices of missing data points
  array[N_obs] int<lower=0> y_obs; //observed values
}

transformed data {
  int<lower=0> N = N_obs + N_mis; //total timeseries length
}

parameters {
  real mu; //drift term (i.e. trend)
  real<lower=0> sd_proc; //variance of process equation
  vector[N-1] z_pro_dev; //non-centered parameterisation term

  real<lower=0> x0; //initial state
  real<lower=0, upper=1> theta;
  //real<lower=0> shape;

}

transformed parameters {
  vector[N-1] pro_dev; //process equation error term
  pro_dev = z_pro_dev * sd_proc; //non-centered parameterisation of pro_dev

  array[N] real x = rep_array(0.0,N); //process vector

  x[1] = x0; //initialise process vector


  for(i in 2:N) {
    if(x[i-1] == 0.0){
      x[i] = 0.0;
    }else{
    x[i] = x[i-1] + mu + pro_dev[i-1]; //estimate current state given history, drift and error
    //x[i] = x[i-1] + pro_dev[i-1]; //estimate current state given history, drift and error
  }
  }

}

model {

  x0 ~ normal(0,1);
  mu ~ normal(0, 1);

  sd_proc ~ normal(0,2); //precise prior to keep sampler off zero
  z_pro_dev ~ std_normal();

  //target += gamma_lpdf(shape | 0.01, 0.01);

 for(i in 1:N_obs){
  //  y_nz[i] ~ poisson_log(x[ii_obs][i]); //estimate non-missing data from process equation and observation error
  if (y_obs[i] == 0) {
      target += log_sum_exp(log(theta),
                            log1m(theta)
                              +  poisson_log_lpmf(y_obs[i] | x[ii_obs][i]));
    } else {
      target += log1m(theta)
                  + poisson_log_lpmf(y_obs[i] | x[ii_obs][i]);
    }
 }
}

generated quantities {
  array[N] int y_pred;
  y_pred = poisson_log_rng(x);
}

