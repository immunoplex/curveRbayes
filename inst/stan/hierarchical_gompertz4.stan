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
                      vector a, vector d, vector b, vector c_par,
                      int noise_model, int is_log, real sigma_obs,
                      real sigma_add, real cv, real nu) {
    real lp = 0;
    for (n in 1:(end - start + 1)) {
      int i = start + n - 1;
      int p = plate_idx[i];
      // Inner exponent clamped; see the note in the model block.
      real lin = -b[p] * (x[i] - c_par[p]);
      real u = exp(fmin(lin, 30.0));
      real mu_i = a[p] + (d[p] - a[p]) * exp(-u);
      real sigma_i = obs_sigma(mu_i, noise_model, is_log, sigma_obs, sigma_add, cv);
      lp += student_t_lpdf(y_slice[n] | nu, mu_i, sigma_i);
    }
    return lp;
  }
}

// hierarchical_gompertz4.stan
//
// Hierarchical 4-parameter Gompertz model for immunoassay standard curves.
// Uses the curveRcore convention:
//
//   y = a + (d - a) * exp(-exp(-b * (x - c)))
//
// where x = log10(concentration), y = log10(response) [or raw response].
// Intrinsically asymmetric — no need for a 5th parameter.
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

  // Prior hyperparameters
  real prior_a_mu;
  real<lower=0> prior_a_sigma;
  real prior_d_mu;
  real<lower=0> prior_d_sigma;
  real prior_log_b_mu;
  real<lower=0> prior_log_b_sigma;
  real prior_c_mu;
  real<lower=0> prior_c_sigma;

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

  vector[N_plates] raw_a;
  vector[N_plates] raw_d;
  vector[N_plates] raw_log_b;
  vector[N_plates] raw_c;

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

  raw_a ~ std_normal();
  raw_d ~ std_normal();
  raw_log_b ~ std_normal();
  raw_c ~ std_normal();

  sigma_obs ~ normal(0, prior_a_sigma);
  nu ~ gamma(2, 0.1);

  // Additive + proportional noise terms (prior-only when noise_model = 0).
  sigma_add ~ normal(0, prior_sigma_add_scale);
  cv        ~ normal(0, prior_cv_scale);

  // Likelihood: curveRcore gompertz4 convention
  // Likelihood, threaded within-chain via reduce_sum (see functions block).
  target += reduce_sum(partial_sum_ll, y, grainsize,
                       plate_idx, x, a, d, b, c_par,
                       noise_model, is_log_response, sigma_obs,
                       sigma_add, cv, nu);

}

generated quantities {
  vector[N_obs] y_pred;
  vector[N_obs] log_lik;

  for (i in 1:N_obs) {
    int p = plate_idx[i];
    // Clamp the inner exponent. Without it, at concentrations far below the
    // inflection point lin grows large and exp(lin) overflows to +Inf; the
    // curve value stays correct (exp(-Inf) = 0 -> mu = a) but the autodiff
    // gradient becomes Inf*0 = NaN and NUTS stalls or diverges. exp(-exp(30))
    // is already 0 to machine precision, so the clamp only engages where the
    // curve is numerically flat at the lower asymptote and is invisible to the
    // likelihood anywhere the data support.
    real lin = -b[p] * (x[i] - c_par[p]);
    real u = exp(fmin(lin, 30.0));
    real mu_val = a[p] + (d[p] - a[p]) * exp(-u);
    real sigma_i = obs_sigma(mu_val, noise_model, is_log_response, sigma_obs, sigma_add, cv);
    y_pred[i]  = student_t_rng(nu, mu_val, sigma_i);
    log_lik[i] = student_t_lpdf(y[i] | nu, mu_val, sigma_i);
  }
}
