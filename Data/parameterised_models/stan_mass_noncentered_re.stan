data {
  int<lower=0> N_modW; // number of observations
  int<lower=1> B_modW; // number of bird groups
  int<lower=1> Yr_modW; // number of year groups
  int<lower=1> D_modW; // number of day groups

  array[N_modW] int sex_modW; //sex predictor where 0 = female, 1 = male and -1 for NAs (as stan can't accept NAs)

  vector[N_modW] Weight_modW; // outcome vector
  vector[N_modW] Size_modW; // outcome vector

  array[N_modW] int<lower=1,upper=B_modW> bird_modW; // bird group
  array[N_modW] int<lower=1,upper=Yr_modW> year1_modW; // year group
  array[N_modW] int<lower=1,upper=D_modW> day_modW; // bird group

  }

transformed data{
  array[N_modW] vector[2] Y_modW;  // multivariate response array
  for (n in 1:N_modW) {
    Y_modW[n] = transpose([Weight_modW[n], Size_modW[n]]);
  }
}

// The parameters accepted by the model. Our model
// accepts two parameters 'mu' and 'sigma'.
parameters {
  //vector[K] beta;       // coefficients for predictors
  real<lower=0> b_sex_modW;
  real intercept_weight_modW;
  real intercept_size_modW;
  real<lower=0> sigma_weight_modW; // constrained to be positive
  real<lower=0> sigma_size_modW; // constrained to be positive
  real<lower=0, upper =1> psex_modW;

  cholesky_factor_corr[2] Lrescor_modW;  // parameters for multivariate linear models

  vector[Yr_modW] z_year_modW;
  real<lower=0> tau_year_modW;
  vector[D_modW] z_day_modW;
  real<lower=0> tau_day_modW;
  vector[B_modW] z_bird_weight_modW;
  real<lower=0> tau_bird_weight_modW;
  vector[B_modW] z_bird_size_modW;
  real<lower=0> tau_bird_size_modW;

  vector[2] deltahat_tilde_modW;
}

transformed parameters {
  vector[B_modW] bird_weight_re_modW;
  bird_weight_re_modW = z_bird_weight_modW * tau_bird_weight_modW;

  vector[B_modW] bird_size_re_modW;
  bird_size_re_modW = z_bird_size_modW * tau_bird_size_modW;

  vector[D_modW] day_re_modW;
  day_re_modW = z_day_modW * tau_day_modW;

  vector[Yr_modW] year_re_modW;
  year_re_modW = z_year_modW * tau_year_modW;
  }

model {
  intercept_weight_modW ~ normal(400, 25);
  intercept_size_modW ~ normal(90, 15);
  //b_day ~ normal(0,10);

  b_sex_modW ~ normal(0, 5);
  psex_modW ~ uniform(0, 1);

  //sigma_weight ~ student_t(3,0, 2.5);
  //sigma_weight ~ normal(0, 50);
  //sigma_weight ~ exponential(1);
  //sigma_weight ~ normal(40,20);
  target += normal_lpdf(sigma_weight_modW | 25, 8) - 1 * normal_lccdf(0 | 25, 8);
  //target += exponential_lpdf(sigma_weight | 1.0 / 40) - 1 * exponential_lccdf(0 | 1.0 / 40);

  //sigma_size ~ weibull(2,2);
  //sigma_size ~ normal(1,5);
  target += normal_lpdf(sigma_size_modW | 1, 2) - 1 * normal_lccdf(0 | 1, 2);

  Lrescor_modW ~ lkj_corr_cholesky(2);

  tau_day_modW ~ cauchy(0, 2.5);
  //tau_day_modW ~ normal(0, 2);
  z_day_modW ~ std_normal();

  //tau_year ~ weibull(2,1);
  //tau_year_modW ~ cauchy(0, 2.5);
  target += exponential_lpdf(tau_year_modW | 1) - 1 * exponential_lccdf(0 | 1);
  //target += normal_lpdf(tau_year_modW | 0, 5) - 1 * normal_lccdf(0 | 0, 5);
  z_year_modW ~ std_normal();

  //tau_bird_weight ~ cauchy(0, 2.5);
  //tau_bird_weight ~ exponential(1);
  target += exponential_lpdf(tau_bird_weight_modW | 1) - 1 * exponential_lccdf(0 | 1);
  //target += normal_lpdf(tau_bird_weight_modW | 0, 5) - 1 * normal_lccdf(0 | 0, 5);
  z_bird_weight_modW ~ std_normal();

  //tau_bird_size ~ cauchy(0, 2.5);
  //tau_bird_size ~ exponential(1);
  target += exponential_lpdf(tau_bird_size_modW | 1) - 1 * exponential_lccdf(0 | 1);
  //target += normal_lpdf(tau_bird_size_modW | 0, 2) - 1 * normal_lccdf(0 | 0, 2);
  z_bird_size_modW ~ std_normal();

  to_vector(deltahat_tilde_modW) ~ std_normal();

  vector[N_modW] mu_weight_modW = rep_vector(0.0, N_modW); //response specific mus
  vector[N_modW] mu_size_modW = rep_vector(0.0, N_modW);

  mu_weight_modW = intercept_weight_modW + day_re_modW[day_modW] + bird_weight_re_modW[bird_modW] + year_re_modW[year1_modW]; //response specific formulae
  mu_size_modW = intercept_size_modW + bird_size_re_modW[bird_modW];

  array[N_modW] vector[2] Mu_modW; //initialise multivariate response mu
  vector[2] sigma_modW = transpose([sigma_weight_modW, sigma_size_modW]); //initialise multivariate response sigma
  matrix[2, 2] LSigma_modW = diag_pre_multiply(sigma_modW, Lrescor_modW); //cholesky factor of residual covariance matrix

   for (n in 1:N_modW){
           Mu_modW[n] = transpose([mu_weight_modW[n], mu_size_modW[n]]);
      }

    for (n in 1:N_modW) {
      if (sex_modW[n] == -1) { //for missing sex data, estimate response using mixture model with probability psex
      target += log_mix(psex_modW, normal_lpdf(Y_modW[n]| Mu_modW[n] + b_sex_modW + (LSigma_modW * deltahat_tilde_modW),sigma_modW), normal_lpdf(Y_modW[n]| Mu_modW[n] + (LSigma_modW * deltahat_tilde_modW),sigma_modW));
      } else {
        sex_modW[n] ~ bernoulli(psex_modW);
        target += normal_lpdf(Y_modW[n] | Mu_modW[n] + b_sex_modW*sex_modW[n] + (LSigma_modW * deltahat_tilde_modW),sigma_modW);
    }
    }
}

generated quantities {
  corr_matrix[2] Rescor = multiply_lower_tri_self_transpose(Lrescor_modW);

  vector<lower=-1,upper=1>[1] rescor;
  for (k in 1:2) { //2 responses
    for (j in 1:(k - 1)) {
      rescor[choose(k - 1, 2) + j] = Rescor[j, k];
    }
  }

  array[Yr_modW] vector[2] Ypred_modW;
  array[Yr_modW] real epred_modW;

  for(n in 1:Yr_modW){
    int sex_pred_modW;

    vector[2] sigma_pred_modW = transpose([sigma_weight_modW, sigma_size_modW]);
    matrix[2, 2] LSigma_pred_modW = diag_pre_multiply(sigma_pred_modW, Lrescor_modW);

    //real mu_weight_pred = mean(day_re) + intercept_weight + mean(bird_weight_re) + year_re[n];
    //real mu_size_pred = intercept_size + mean(bird_size_re); //marginal effect?

    real mu_weight_pred_modW = intercept_weight_modW  + year_re_modW[n];
    real mu_size_pred_modW = intercept_size_modW; //conditional effect

    vector[2] Mu_pred_modW = transpose([mu_weight_pred_modW, mu_size_pred_modW]);

    sex_pred_modW = bernoulli_rng(psex_modW);
    Ypred_modW[n] =  multi_normal_cholesky_rng(Mu_pred_modW + b_sex_modW*sex_pred_modW, LSigma_pred_modW);
    epred_modW[n] = mu_weight_pred_modW + b_sex_modW*sex_pred_modW;
    //Y_epred_modW[n][2] = mean(Ypred_modW[n][2]);
  }
}
