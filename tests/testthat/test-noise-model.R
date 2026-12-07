# Additive + proportional noise model (curveRbayes 0.6.0) and the shared
# response adjustment. Replaces the power-of-mean term exp(log_sigma0 +
# slope * log|mu|), which was undefined on a log10 response.
# Origin: ELISA project 118 (absorbance; log vs linear LLOQ/ULOQ trade-off).

fake_fit_np <- function(S = 300, add_prop = FALSE) {
  set.seed(11)
  d <- list(`a[1]` = rnorm(S, -1.5, 0.02), `b[1]` = rnorm(S, 0.45, 0.01),
            `c_par[1]` = rnorm(S, 1.5, 0.02), `d[1]` = rnorm(S, 0.5, 0.01),
            sigma_obs = abs(rnorm(S, 0.05, 0.003)), nu = runif(S, 10, 30))
  if (add_prop) { d$sigma_add <- abs(rnorm(S, 0.01, 0.001)); d$cv <- abs(rnorm(S, 0.05, 0.003)) }
  list(model_family = "logistic4", draws = d,
       stan_data = list(noise_model = as.integer(add_prop)))
}

test_that("the per-draw noise SD is curveRcore::noise_sd()", {
  f  <- fake_fit_np(add_prop = TRUE)
  nz <- .noise_draws(f, is_log_response = TRUE)
  expect_identical(nz$model, "add_prop")
  mu <- c(-1.5, -1, 0, 0.4)
  expect_equal(.obs_noise_sigma(mu, 7, nz),
               curveRcore::noise_sd(mu, "add_prop", sigma_add = f$draws$sigma_add[7],
                                    cv = f$draws$cv[7], is_log_response = TRUE))
  # Finite and positive across the log10 = 0 crossing that broke the old term.
  s <- .obs_noise_sigma(seq(-3, 1, 0.1), 1, nz)
  expect_true(all(is.finite(s) & s > 0))
  nz0 <- .noise_draws(fake_fit_np(), TRUE)
  expect_identical(nz0$model, "constant")
  expect_equal(.obs_noise_sigma(mu, 3, nz0), rep(nz0$sigma_obs[3], 4))
})

test_that("add_prop widens log-scale noise at the low end, and labels the mode", {
  g <- curveRcore::generate_prediction_grid(std_curve_conc = 1000, n_grid = 30,
                                            grid_min_conc = 1e-3, grid_max_conc = NULL,
                                            is_log_independent = TRUE)
  ga <- predict_grid_bayes(g, fake_fit_np(add_prop = TRUE), n_draws = 200, seed = 1)
  gc <- predict_grid_bayes(g, fake_fit_np(), n_draws = 200, seed = 1)
  expect_true(all(ga$noise_mode == "measurement_add_prop"))
  expect_true(all(gc$noise_mode == "measurement_homoscedastic"))
  nz <- .noise_draws(fake_fit_np(add_prop = TRUE), TRUE)
  expect_gt(.obs_noise_sigma(-1.5, 1, nz), .obs_noise_sigma(0.5, 1, nz))
})

test_that("samples get the standards' transform via response_adjustment", {
  std <- data.frame(dilution = 10^(0:4), od = c(3, 1.2, 0.3, 0.05, 0.01), included = TRUE)
  smp <- data.frame(sampleid = c("s1", "s2", "s3"), od = c(-0.004, 0.2, 1.5))
  adj <- curveRcore::compute_response_adjustment(std, "od", TRUE, samples = smp)
  expect_equal(adj$offset, 0.005)
  out <- predict_samples_bayes(smp, fake_fit_np(add_prop = TRUE), response_variable = "od",
                               n_draws = 100, seed = 2, response_adjustment = adj)
  expect_equal(out$observed_response_fit, log10(smp$od + 0.005))
  expect_equal(out$observed_response_fit[1], log10(0.001))
  expect_equal(out$raw_assay_response, smp$od)
  # NULL keeps the legacy transform.
  leg <- predict_samples_bayes(smp, fake_fit_np(), response_variable = "od",
                               n_draws = 100, seed = 2)
  expect_equal(leg$observed_response_fit, log10(pmax(smp$od, 1e-6)))
})

test_that("build_stan_data carries the noise model, not the old switch", {
  std <- data.frame(curve_id = rep(1:2, each = 5),
                    concentration = rep(log10(c(1, 10, 100, 1000, 1e4)), 2),
                    od = log10(rep(c(0.02, 0.1, 0.5, 1.5, 2.5), 2)))
  pr <- compute_dynamic_priors(std, "od", is_log_response = TRUE)
  expect_equal(pr$prior_cv_scale, 0.2)
  expect_equal(pr$prior_sigma_add_scale, 0.1 * (2.5 - 0.02))
  expect_false(any(grepl("log_sigma", names(pr))))
  map <- c(`1` = 1L, `2` = 2L)
  sd0 <- build_stan_data(std, "od", pr, curve_id_map = map)
  expect_identical(sd0$noise_model, 0L)
  expect_identical(sd0$is_log_response, 1L)
  sd1 <- build_stan_data(std, "od", pr, curve_id_map = map, noise_model = "add_prop",
                         is_log_response = TRUE)
  expect_identical(sd1$noise_model, 1L)
  expect_false(any(grepl("hetero|log_sigma", names(sd1))))
  expect_error(build_stan_data(std, "od", pr, curve_id_map = map, noise_model = "power"),
               "noise_model")
})

test_that("no Stan model keeps the power-of-mean term", {
  stan_dir <- system.file("stan", package = "curveRbayes")
  files <- list.files(stan_dir, pattern = "[.]stan$", full.names = TRUE)
  expect_length(files, 15L)   # 5 families x production, collapsed, medium (0.8.0)
  for (f in files) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    expect_false(grepl("log_sigma0|log_sigma_slope|use_heteroscedastic", txt), info = basename(f))
    expect_true(grepl("obs_sigma(", txt, fixed = TRUE), info = basename(f))
  }
})

test_that("the population summary leaves out the unused noise terms", {
  mk <- function(nm) list(draws = data.frame(mu_a = rnorm(50), sigma_obs = abs(rnorm(50)),
                                             sigma_add = abs(rnorm(50)), cv = abs(rnorm(50)),
                                             nu = 5 + runif(50)),
                          stan_data = list(noise_model = nm))
  expect_setequal(extract_population_summary(mk(0L))$term, c("mu_a", "sigma_obs", "nu"))
  expect_setequal(extract_population_summary(mk(1L))$term, c("mu_a", "sigma_add", "cv", "nu"))
})

# ── Full Stan fit: simulated absorbance with additive + proportional noise ────
test_that("add_prop fit on simulated absorbance recovers the noise terms", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  tryCatch(cmdstanr::cmdstan_path(), error = function(e) skip("CmdStan not installed"))

  set.seed(118)
  conc <- 1000 / 3^(0:9)
  sim <- do.call(rbind, lapply(1:6, function(p) {
    mu <- 0.05 + (2.8 - 0.05) / (1 + (conc / (8 * 1.1^p))^-1.1)
    od <- mu + rnorm(length(mu), 0, sqrt(0.008^2 + (0.06 * mu)^2))
    data.frame(curve_id = p, plate = p, dilution = 1000 / conc, od = od, included = TRUE)
  }))
  smp <- data.frame(curve_id = 1:6, sampleid = paste0("s", 1:6), dilution = 1,
                    od = c(-0.003, 0.02, 0.2, 0.8, 1.6, 2.4), included = TRUE)
  adj <- curveRcore::compute_response_adjustment(sim, "od", TRUE, samples = smp)
  expect_gt(adj$offset, 0)
  pp <- curveRcore::preprocess_standards(sim, antigen_settings = list(standard_curve_concentration = 1000),
                                         response_variable = "od",
                                         independent_variable = "concentration",
                                         is_log_response = TRUE, is_log_independent = TRUE,
                                         apply_prozone = FALSE, response_adjustment = adj)
  expect_warning(
    res <- fit_calibration_bayes(pp$data, samples = smp, response_var = "od",
                                 model_names = "logistic4", std_curve_conc = 1000,
                                 chains = 2L, warmup = 400L, sampling = 400L, seed = 7,
                                 n_draws_predict = 100L, use_heteroscedastic_noise = TRUE,
                                 response_adjustment = pp$response_adjustment),
    "deprecated")
  expect_identical(res$meta$noise_model, "add_prop")
  expect_equal(res$meta$response_offset, adj$offset)
  pop <- res$population$params
  expect_true(all(c("sigma_add", "cv") %in% pop$term))
  expect_false("sigma_obs" %in% pop$term)
  cv_hat <- pop$estimate[pop$term == "cv"]
  sa_hat <- pop$estimate[pop$term == "sigma_add"]
  expect_gt(cv_hat, 0.03); expect_lt(cv_hat, 0.10)
  expect_gt(sa_hat, 0.002); expect_lt(sa_hat, 0.03)
  expect_true(isTRUE(res$population$fit_diag$converged))
  s1 <- res$plates[["1"]]$samples
  expect_equal(s1$observed_response_fit, log10(-0.003 + adj$offset))
})
