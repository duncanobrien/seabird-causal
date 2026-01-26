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

  real ord_beta_reg_rng(real mu, real phi, real cutzero, real cutone) {

    vector[2] thresh;
    thresh[1] = cutzero;
    thresh[2] = cutzero + exp(cutone);
    vector[3] beta_reg_probs;
    beta_reg_probs[1] = 1 - inv_logit(mu   - thresh[1]); //pr0
    beta_reg_probs[2] = inv_logit(mu   - thresh[1]) - inv_logit(mu   - thresh[2]); //prcont
    beta_reg_probs[3] = inv_logit(mu   - thresh[2]); //pr1

    real draw = categorical_rng(beta_reg_probs);

    real pred;

    if(draw==1) {
            pred = 0;
          } else if(draw==2) {
            pred = beta_rng(inv_logit(mu)*phi,(1 - inv_logit(mu))*phi);
          } else {
            pred = 1;
          }

    return pred;
  }
}

data {
  int<lower=0> N; // number of observations
  int<lower=1> B; // number of bird groups
  int<lower=1> Yr; // number of year groups
  int<lower=1> D; // number of day groups

  array[N] int sex; //sex predictor where 0 = female, 1 = male and -1 for NAs (as stan can't accept NAs)

  vector[N] forag_time; // outcome vector
  //vector[N] wet_time; // outcome vector
  //vector[N] dry_time; // outcome vector
  //vector[N] fly_colony_time; // outcome vector

  array[N] int<lower=1,upper=B> bird; // bird group
  array[N] int<lower=1,upper=Yr> year1; // year group
  array[N] int<lower=1,upper=D> day; // bird group

  }

// The parameters accepted by the model. Our model
// accepts two parameters 'mu' and 'sigma'.
parameters {
  real b_sex_forag;
  //real b_sex_wet;
  //real b_sex_dry;
  //real b_sex_fly_colony;

  real intercept_forag;
  //real<lower=0,upper=1> intercept_wet;
  //real<lower=0,upper=1> intercept_dry;
  //real<lower=0,upper=1> intercept_fly_colony;

  real<lower=0> phi_forag; // constrained to be positive
  //real<lower=0> phi_wet; // constrained to be positive
  //real<lower=0> phi_dry; // constrained to be positive
  //real<lower=0> phi_fly_colony; // constrained to be positive

  real<lower=0,upper =1> psex;

  real cutzero_forag;
  real cutone_forag;
  //real cutzero_wet;
  //real cutone_wet;
  //real cutzero_dry;
  //real cutone_dry;
  //real cutzero_fly_colony;
  //real cutone_fly_colony;

  vector[Yr] z_year_forag;
  real<lower=0> tau_year_forag;
  vector[B] z_bird_forag;
  real<lower=0> tau_bird_forag;
  vector[D] z_day_forag;
  real<lower=0> tau_day_forag;

}

transformed parameters {
  vector[B] bird_re_forag;
  bird_re_forag = z_bird_forag * tau_bird_forag;

  vector[Yr] year_re_forag;
  year_re_forag = z_year_forag * tau_year_forag;

  vector[D] day_re_forag;
  day_re_forag = z_day_forag * tau_day_forag;

  }

model {
  intercept_forag ~ normal(0,5);
  //intercept_wet ~ normal(0.5,0.2);
  //intercept_dry ~ normal(0.5,0.2);
  //intercept_fly_colony ~ normal(0.5,0.2);

  psex ~ uniform(0,1);

  b_sex_forag ~ normal(0,10);
  //b_sex_wet ~ std_normal();
  //b_sex_dry ~ std_normal();
  //b_sex_fly_colony ~ std_normal();

  tau_year_forag ~ exponential(0.01);
  z_year_forag ~ std_normal();

  target += exponential_lpdf(tau_bird_forag | 0.01) - 1 * exponential_lccdf(0 | 0.01);
  z_bird_forag ~ std_normal();

  target += exponential_lpdf(tau_day_forag | 0.01) - 1 * exponential_lccdf(0 | 0.01);
  z_day_forag ~ std_normal();

  vector[N] mu_forag = rep_vector(0.0, N); //response specific mus
  //vector[N] mu_wet = rep_vector(0.0, N);
  //vector[N] mu_dry = rep_vector(0.0, N);
  //vector[N] mu_fly_colony = rep_vector(0.0, N);

  mu_forag = intercept_forag + bird_re_forag[bird] + day_re_forag[day] + year_re_forag[year1]; //response specific formulae
  //mu_wet = rep_vector(intercept_wet, N);
  //mu_dry = rep_vector(intercept_dry, N); //response specific formulae
  //mu_fly_colony = rep_vector(intercept_fly_colony, N);

  target += exponential_lpdf(phi_forag | 0.1);
  //target += exponential_lpdf(phi_wet | 0.1);
  //target += exponential_lpdf(phi_dry | 0.1);
  //target += exponential_lpdf(phi_fly_colony | 0.1);

  target += induced_dirichlet_lpdf(cutzero_forag | [1,1,1]', 0, 1,cutzero_forag,cutone_forag);
  target += induced_dirichlet_lpdf(cutone_forag | [1,1,1]', 0, 2,cutzero_forag,cutone_forag);

    for (n in 1:N) {
      if (sex[n] == -1) { //for missing sex data, estimate response using mixture model with probability psex
      target += log_mix(psex, ord_beta_reg_lpdf(forag_time[n]| mu_forag[n] + b_sex_forag,phi_forag,cutzero_forag, cutone_forag), ord_beta_reg_lpdf(forag_time[n]| mu_forag[n],phi_forag,cutzero_forag, cutone_forag));
      } else {
        sex[n] ~ bernoulli(psex);
        target += ord_beta_reg_lpdf(forag_time[n] | mu_forag[n] + b_sex_forag*sex[n],phi_forag, cutzero_forag, cutone_forag);
    }
   }
}

generated quantities {

  vector[Yr] Ypred_forag;
  vector[Yr] epred_forag;

  for(n in 1:Yr){
    int sex_pred;

    //real mu_weight_pred = intercept_weight  + year_re[n];
    //real mu_size_pred = intercept_size; //conditional effect

    //real mu_wet_pred = intercept_wet;
    //real mu_dry_pred = intercept_dry;
    //real mu_fly_colony_pred = intercept_fly_colony;
    //conditional effect

    sex_pred = bernoulli_rng(psex);
    real mu_forag_pred = intercept_forag + year_re_forag[n] + b_sex_forag*sex_pred;
    real thresh1 = cutzero_forag;
    real thresh2 = cutzero_forag + exp(cutone_forag);
    epred_forag[n] = 0 + (inv_logit(mu_forag_pred - thresh1)-inv_logit(mu_forag_pred - thresh2))*inv_logit(mu_forag_pred) + inv_logit(mu_forag_pred - thresh2);
    Ypred_forag[n] = ord_beta_reg_rng(mu_forag_pred, phi_forag,cutzero_forag,cutone_forag);
 }
}
