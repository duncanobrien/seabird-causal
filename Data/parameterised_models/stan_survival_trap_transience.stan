//https://mc-stan.org/docs/stan-users-guide/latent-discrete.html#individual-cormack-jolly-seber-model
//https://github.com/stan-dev/example-models/blob/master/BPA/Ch.07/cjs_trap.stan
// Transience effect is related to the likelihood of not recapturing transient individuals who leave the study area or die shortly after being captured.
// While Trap dependence effect is about how previous captures (generally resightings rather than captures after the first marking) influence an individual's likelihood of being captured again
//We deal with Transience by modelling first year survival and later years survival seperately, as follows

functions {
  //find time index of first capture
  int first_capture(array[] int y_i) {
    for (k in 1 : size(y_i)) {
      if (y_i[k]) {
        return k;
      }
    }
    return 0;
  }

  //find time index of first capture
  int last_capture(array[] int y_i) {
    for (k_rev in 0 : (size(y_i) - 1)) {
      int k = size(y_i) - k_rev;
      if (y_i[k]) {
        return k;
      }
    }
    return 0;
  }

  matrix prob_uncaptured(int nind, int n_occasions, matrix p, matrix phi) { //i.e. the latent state
    matrix[nind, n_occasions] chi;

    for (i in 1 : nind) {
      chi[i, n_occasions] = 1.0;
      for (t in 1 : (n_occasions - 1)) {
        int t_curr = n_occasions - t; //current time point
        int t_next = t_curr + 1; //next time point

        chi[i, t_curr] = (1 - phi[i, t_curr])
                         + phi[i, t_curr] * (1 - p[i, t_next - 1])
                           * chi[i, t_next]; //marginalisation formula for not recapturing an individual
                           //phi = survival probability & p = encounter probability
                           //https://mc-stan.org/docs/stan-users-guide/latent-discrete.html#collective-cormack-jolly-seber-model
      }
    }
    return chi;
  }
}
data {
  int<lower=0> nind_modS; // Number of individuals
  int<lower=2> n_occasions_modS; // Number of capture occasions
  array[nind_modS, n_occasions_modS] int<lower=0, upper=1> y_modS; // Capture-history
  array[nind_modS, n_occasions_modS - 1] int<lower=1, upper=2> m_modS; // Trap dependence marker
  array[nind_modS, n_occasions_modS - 1] int<lower=1, upper=2> age_modS; // Transience marker
}
transformed data {
  int n_occ_minus_1 = n_occasions_modS - 1;
  array[nind_modS] int<lower=0, upper=n_occasions_modS> first;
  array[nind_modS] int<lower=0, upper=n_occasions_modS> last;

  for (i in 1 : nind_modS) {
    first[i] = first_capture(y_modS[i]);
  }
  for (i in 1 : nind_modS) {
    last[i] = last_capture(y_modS[i]);
  }
}
parameters {
  array[2] real<lower=0, upper=1> mean_phi_modS; // Mean survival
  array[2] real<lower=0, upper=1> beta_modS; // Mean recapture
  real<lower=0> sigma_phi_modS;
  real<lower=0> sigma_p_modS;
  vector[n_occ_minus_1] z_phi_modS;
  vector[n_occ_minus_1] z_p_modS;
}

transformed parameters {
  matrix<lower=0, upper=1>[nind_modS, n_occ_minus_1] phi_modS; //survival probability
  matrix<lower=0, upper=1>[nind_modS, n_occ_minus_1] p_modS; //encounter probability
  matrix<lower=0, upper=1>[nind_modS, n_occasions_modS] chi_modS; //marginalised probability of never recapturing. I.e. the latent state
  array[2] real mu_modS;
  vector[n_occ_minus_1] epsilon_phi_modS;
  epsilon_phi_modS = z_phi_modS * sigma_phi_modS;

  vector[n_occ_minus_1] epsilon_p_modS;
  epsilon_p_modS = z_p_modS * sigma_p_modS;

  mu_modS = logit(mean_phi_modS);

  // Constraints
  for (i in 1 : nind_modS) {
    for (t in 1 : (first[i] - 1)) {
      phi_modS[i, t] = 0;
      p_modS[i, t] = 0;
    } //preallocate probabilities to 0 for measurements prior to first capture
    for (t in first[i] : n_occ_minus_1) {
      phi_modS[i, t] = inv_logit(mu_modS[age_modS[i, t]] + epsilon_phi_modS[t]); //non-centered parameterisation of survival linear predictor with random effect of time
      p_modS[i, t] = inv_logit(beta_modS[m_modS[i, t]] + epsilon_p_modS[t]); //non-centered parameterisation of encounter linear predictor with varying mean (based on trap dependency) with random effect of time
    }
  }

  chi_modS = prob_uncaptured(nind_modS, n_occasions_modS, p_modS, phi_modS);
}
model {
  z_phi_modS ~ std_normal();
  z_p_modS ~ std_normal();

  sigma_phi_modS ~ normal(5, 3);
  //target += normal_lpdf(sigma_phi | 5, 2.5) - 1 * normal_lccdf(0 | 5, 2.5);

  sigma_p_modS ~ normal(5, 3);
  //target += normal_lpdf(sigma_p | 5, 2.5) - 1 * normal_lccdf(0 | 5, 2.5);

  // Likelihood
  for (i in 1 : nind_modS) {
    if (first[i] > 0) { //only use individuals that have been captured at least once
      for (t in (first[i] + 1) : last[i]) {
        1 ~ bernoulli(phi_modS[i, t - 1]); //current survival depends on probability of previous time point
        y_modS[i, t] ~ bernoulli(p_modS[i, t - 1]); //current recapture depends on probability of previous time point
      }
      1 ~ bernoulli(chi_modS[i, last[i]]); //probability of not being recaptured influenced by whether current individual is ever recaptured
    }
  }
}
generated quantities {
  vector<lower=0, upper=1>[n_occ_minus_1] phi_ann;

  for (t in 1:n_occ_minus_1){
    //phi_ann[t] = 1 / (1+exp(-(mu_modS[1] + epsilon_phi_modS[t]))); //back transform to average yearly survival
    phi_ann[t] = inv_logit(mu_modS[1] + epsilon_phi_modS[t]); //back transform to average yearly survival

    }
}
