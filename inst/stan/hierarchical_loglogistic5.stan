functions {
  // Observation-noise SD on the fitting scale (same as curveRcore::noise_sd()).
  //   noise_model 0: constant, sigma_obs.
  //   noise_model 1: additive + proportional on the raw mean,
  //     sigma_raw^2 = sigma_add^2 + (cv * mu_raw)^2. On a log10 response
  //     mu_raw = 10^mu and sigma = sigma_raw / (mu_raw * ln 10) (delta method),
  //     evaluated on the log scale so it can neither overflow nor reach 0.
  real obs_sigma(real mu, int noise_model, int is_log,
                 real sigma_obs, real sigma_add, real cv) {
    if (noise_model == 0) return sigma_obs;
    if (is_log) {
      real lm = mu * log(10);
      return exp(0.5 * log_sum_exp(2 * log(sigma_add), 2 * (log(cv) + lm))
                 - lm - log(log(10)));
    }
    return sqrt(square(sigma_add) + square(cv * mu));
  }

  // Partial log-likelihood over the observation slice [start, end]. reduce_sum
  // shards the sum across TBB threads within a chain; with threads_per_chain = 1
  // it runs as a single serial loop with negligible overhead, so it is safe as a
  // default. The noise model here is identical to the serial version it replaces.
  real partial_sum_ll(array[] real y_slice, int start, int end,
                      array[] int plate_idx, vector x,
                      vector a, vector d, vector b, vector c_par, vector g,
                      int noise_model, int is_log, real sigma_obs,
                      real sigma_add, real cv, real nu) {
    real lp = 0;
    for (n in 1:(end - start + 1)) {
      int i = start + n - 1;
      int p = plate_idx[i];
      real inner = 1.0 + g[p] * exp(-b[p] * (x[i] - c_par[p]));
      real mu_i = a[p] + (d[p] - a[p]) * pow(inner, -1.0 / g[p]);
      real sigma_i = obs_sigma(mu_i, noise_model, is_log, sigma_obs, sigma_add, cv);
      lp += student_t_lpdf(y_slice[n] | nu, mu_i, sigma_i);
    }
    return lp;
  }
}

// hierarchical_loglogistic5.stan
//
// Hierarchical 5-parameter Richards (generalised logistic) model.
// curveRcore convention:
//
//   y = a + (d - a) * (1 + g * exp(-b * (x - c)))^(-1/g)
//
// This is a different asymmetric family from logistic5:
//   - logistic5 uses power-of-sigmoid asymmetry
//   - loglogistic5 uses Richards/generalised-logistic asymmetry
// Both reduce to the 4PL when g = 1.
//
// Noise model (data: noise_model):
//   0 = constant:              sigma_i = sigma_obs
//   1 = additive+proportional: sigma_raw = sqrt(sigma_add^2 + (cv * mu_raw)^2),
//       converted to the log10 scale by the delta method when is_log_response.
//   See obs_sigma() and curveRcore::noise_sd().

data {
  int<lower=1> N_obs;
  int<lower=1> N_plates;
  int<lower=1> grainsize;
  array[N_obs] int<lower=1, upper=N_plates> plate_idx;
  vector[N_obs] x;
  array[N_obs] real y;

  real prior_a_mu;
  real<lower=0> prior_a_sigma;
  real prior_d_mu;
  real<lower=0> prior_d_sigma;
  real prior_log_b_mu;
  real<lower=0> prior_log_b_sigma;
  real prior_c_mu;
  real<lower=0> prior_c_sigma;
  real<lower=0> prior_log_g_sd;
  real<lower=0> prior_log_g_plate_sd;

  // Noise model: 0 = constant (sigma_obs), 1 = additive + proportional
  int<lower=0, upper=1> noise_model;
  int<lower=0, upper=1> is_log_response;
  real<lower=0> prior_sigma_add_scale;   // raw response units
  real<lower=0> prior_cv_scale;          // fraction
}

parameters {
  real mu_a;
  real<lower=0> sigma_a;
  real mu_d;
  real<lower=0> sigma_d;
  real mu_log_b;
  real<lower=0> sigma_log_b;
  real mu_c;
  real<lower=0> sigma_c;
  real mu_log_g;
  real<lower=0> sigma_log_g;

  vector[N_plates] raw_a;
  vector[N_plates] raw_d;
  vector[N_plates] raw_log_b;
  vector[N_plates] raw_c;
  vector[N_plates] raw_log_g;

  real<lower=0> sigma_obs;
  real<lower=2> nu;
  // Additive + proportional noise terms: always declared (prior-only when
  // noise_model = 0), so the parameter set is the same for both models.
  real<lower=0> sigma_add;
  real<lower=0> cv;
}

transformed parameters {
  vector[N_plates] a = mu_a + sigma_a * raw_a;
  vector[N_plates] d = mu_d + sigma_d * raw_d;
  vector[N_plates] log_b = mu_log_b + sigma_log_b * raw_log_b;
  vector[N_plates] b = exp(log_b);
  vector[N_plates] c_par = mu_c + sigma_c * raw_c;
  vector[N_plates] log_g = mu_log_g + sigma_log_g * raw_log_g;
  vector[N_plates] g = exp(log_g);
}

model {
  mu_a ~ normal(prior_a_mu, prior_a_sigma);
  // Between-plate SDs use a half-Cauchy rather than a half-Normal. With few
  // plates the group-level scale is weakly identified, and a heavy tail lets
  // it escape a mis-chosen prior scale instead of being pinned near it
  // (Gelman 2006; Polson & Scott 2012). Measured neutral at 3-30 plates on
  // the current scales, so this is insurance rather than a fix.
  sigma_a ~ cauchy(0, prior_a_sigma * 0.5);
  mu_d ~ normal(prior_d_mu, prior_d_sigma);
  sigma_d ~ cauchy(0, prior_d_sigma * 0.5);
  mu_log_b ~ normal(prior_log_b_mu, prior_log_b_sigma);
  sigma_log_b ~ cauchy(0, 0.5);
  mu_c ~ normal(prior_c_mu, prior_c_sigma);
  sigma_c ~ cauchy(0, prior_c_sigma * 0.5);
  mu_log_g ~ normal(0, prior_log_g_sd);
  sigma_log_g ~ normal(0, prior_log_g_plate_sd);

  raw_a ~ std_normal();
  raw_d ~ std_normal();
  raw_log_b ~ std_normal();
  raw_c ~ std_normal();
  raw_log_g ~ std_normal();

  sigma_obs ~ normal(0, prior_a_sigma);
  nu ~ gamma(2, 0.1);

  // Additive + proportional noise terms (prior-only when noise_model = 0).
  sigma_add ~ normal(0, prior_sigma_add_scale);
  cv        ~ normal(0, prior_cv_scale);

  // curveRcore loglogistic5:
  //   y = a + (d - a) * (1 + g * exp(-b * (x - c)))^(-1/g)
  // Likelihood, threaded within-chain via reduce_sum (see functions block).
  target += reduce_sum(partial_sum_ll, y, grainsize,
                       plate_idx, x, a, d, b, c_par, g,
                       noise_model, is_log_response, sigma_obs,
                       sigma_add, cv, nu);

}

generated quantities {
  vector[N_obs] y_pred;
  vector[N_obs] log_lik;

  for (i in 1:N_obs) {
    int p = plate_idx[i];
    real inner = 1.0 + g[p] * exp(-b[p] * (x[i] - c_par[p]));
    real mu_val = a[p] + (d[p] - a[p]) * pow(inner, -1.0 / g[p]);
    real sigma_i = obs_sigma(mu_val, noise_model, is_log_response, sigma_obs, sigma_add, cv);
    y_pred[i]  = student_t_rng(nu, mu_val, sigma_i);
    log_lik[i] = student_t_lpdf(y[i] | nu, mu_val, sigma_i);
  }
}
