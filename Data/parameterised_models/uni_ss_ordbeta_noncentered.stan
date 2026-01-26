functions { //functions provided by the ordbetareg package
   real ord_beta_reg_lpdf(real y, real mu, real phi, real cutzero, real cutone) {

    vector[2] thresh;
    thresh[1] = cutzero;
    thresh[2] = cutzero + exp(cutone);

  if(y==0) {
      return log1m_inv_logit(mu - thresh[1]);
    } else if(y==1) {
      return log_inv_logit(mu  - thresh[2]);
    } else {
      return log_diff_exp(log_inv_logit(mu   - thresh[1]), log_inv_logit(mu - thresh[2])) +
                beta_lpdf(y|exp(log_inv_logit(mu) + log(phi)),exp(log1m_inv_logit(mu) + log(phi)));
    }
  }

  real induced_dirichlet_lpdf(real nocut, vector alpha, real phi, int cutnum, real cut1, real cut2) {
    int K = num_elements(alpha);
    vector[K-1] c = [cut1, cut1 + exp(cut2)]';
    vector[K - 1] sigma = inv_logit(phi - c);
    vector[K] p;
    matrix[K, K] J = rep_matrix(0, K, K);

    if(cutnum==1) {

    // Induced ordinal probabilities
    p[1] = 1 - sigma[1];
    for (k in 2:(K - 1))
      p[k] = sigma[k - 1] - sigma[k];
    p[K] = sigma[K - 1];

    // Baseline column of Jacobian
    for (k in 1:K) J[k, 1] = 1;

    // Diagonal entries of Jacobian
    for (k in 2:K) {
      real rho = sigma[k - 1] * (1 - sigma[k - 1]);
      J[k, k] = - rho;
      J[k - 1, k] = rho;
    }

    // divide in half for the two cutpoints

    // don't forget the ordered transformation

      return   dirichlet_lpdf(p | alpha)
           + log_determinant(J) + cut2;

    } else {

      return(0);

    }


  }

  real induced_dirichlet_rng(vector alpha, real phi, int cutnum, real cut1, real cut2) {

    int K = num_elements(alpha);
    vector[K] p;
    vector[K-1] cutpoints;

    // need to reverse the steps
    // first get the dirichlet probabilities conditional on alpha

    p = dirichlet_rng(alpha);

    // then do the *reverse* transformation to get cutpoints

    for(k in 1:(K-1)) {

       if(k==1) {

          cutpoints[k] = phi - logit(1 - p[k]);

       } else {

          cutpoints[k] = phi - logit(inv_logit(phi - cutpoints[k-1]) - p[k]);

       }

    }

    return  cutpoints[cutnum];
  }
}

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
  real<lower=0> sd_proc; //variance of process equation

  array[N_mis] real<lower=0, upper=1> y_mis; //vector of missing datapoints to estimate
  real<lower=0, upper=1> x0; //initial state
  //vector[N] pro_dev;
  vector[N] z_pro_dev; //non-centered parameterisation term

  real<lower=0> phi;  // precision parameter
  real cutzero;
  real cutone;
}

transformed parameters {
  array[N] real<lower=0, upper=1> y; //combined y_obs and y_mis vector
  y[ii_obs] = y_obs; //label y indices as missing or non-missing
  y[ii_mis] = y_mis;

  vector[N] pro_dev; //process equation error term
  pro_dev = z_pro_dev * sd_proc; //non-centered parameterisation of pro_dev

  vector[N] x = rep_vector(0.0, N); //process vector

  x[1] = x0; //initialise process vector

  for(i in 2:N) {
    x[i] = x[i-1] + mu + pro_dev[i-1]; //estimate current state given history, drift and error
  }

}

model {

  x0 ~ normal(y[1], 1);
  mu ~ normal(0, 1);

  //sd_proc ~ inv_gamma(6,6); //precise prior to keep sampler off zero
  sd_proc ~  exponential(1); //precise prior to keep sampler off zero
  //target += normal_lpdf(sd_proc | 0, 3) - 1 * normal_lccdf(0 | 0, 3);

  //z_pro_dev ~ std_normal();
  z_pro_dev ~ normal(0, 0.2);

  target += exponential_lpdf(phi | 0.1);
  target += induced_dirichlet_lpdf(cutzero | [1,1,1]', 0, 1,cutzero,cutone);
  target += induced_dirichlet_lpdf(cutone | [1,1,1]', 0, 2,cutzero,cutone);

  for(i in 1:N){
    target += ord_beta_reg_lpdf(y[i] | x[i], phi, cutzero, cutone);
  }
}
