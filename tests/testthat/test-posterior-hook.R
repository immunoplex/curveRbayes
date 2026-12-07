# test-posterior-hook.R -- opt-in prior-based posterior columns (curveRcore >= 0.13.0)
library(curveRcore)
skip_if_no_cmdstanr <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) skip("cmdstanr not available")
  tryCatch(cmdstanr::cmdstan_path(), error = function(e) skip("CmdStan not installed"))
}
data("bead_assay_example", package = "curveRcore")
.prep <- function(ids) {
  s <- bead_assay_example$standards[bead_assay_example$standards$curve_id %in% ids, ]
  p <- curveRcore::preprocess_standards(data = s, antigen_settings = list(standard_curve_concentration = 10000),
    response_variable = "mfi", independent_variable = "concentration", is_log_response = TRUE, is_log_independent = TRUE, apply_prozone = TRUE)
  list(standards = p$data, samples = bead_assay_example$samples[bead_assay_example$samples$curve_id %in% ids, ])
}
.fit <- function(d, ...) fit_calibration_bayes(standards = d$standards, samples = d$samples, response_var = "mfi",
  model_names = "logistic4", std_curve_conc = 10000, chains = 2, warmup = 200, sampling = 200, seed = 1,
  n_draws_predict = 100, ...)

test_that("posterior is off by default and refuses unsupported modes", {
  d <- .prep(1)
  expect_error(fit_calibration_bayes(d$standards, d$samples, response_var = "mfi", std_curve_conc = 10000,
    posterior = TRUE, bayes_single_plate = TRUE), "bayes_single_plate")
  expect_error(fit_calibration_bayes(d$standards, d$samples, response_var = "mfi", std_curve_conc = 10000,
    posterior = TRUE, is_log_independent = FALSE), "is_log_independent")
})

test_that("posterior columns are added beside the existing ones and leave them unchanged", {
  skip_if_no_cmdstanr(); skip_on_cran()
  d <- .prep(c(1, 2))
  off <- .fit(d); on <- .fit(d, posterior = TRUE, posterior_min_samples = 10L)
  so <- tidy_samples(off); sn <- tidy_samples(on)
  expect_true(all(posterior_columns()$column %in% names(sn)))
  expect_false(any(posterior_columns()$column %in% names(so)))
  expect_equal(sn$final_concentration, so$final_concentration)
  expect_equal(sn$q_lo %||% 0, so$q_lo %||% 0)
  expect_true(all(sn$posterior_rule == POSTERIOR_RULE_VERSION))
  expect_true(isTRUE(on$meta$posterior))
  expect_false(isTRUE(off$meta$posterior))
  ok <- sn$post_status == "ok"
  expect_true(any(ok))
  expect_true(all(sn$post_q_lo[ok] <= sn$post_q_med[ok] + 1e-9))
})

test_that("a stored prior is honoured and recorded", {
  skip_if_no_cmdstanr(); skip_on_cran()
  d <- .prep(1)
  r <- .fit(d, posterior = TRUE, posterior_prior = list(location = 2, sd = 0.7))
  s <- tidy_samples(r)
  expect_true(all(s$prior_source == "stored")); expect_true(all(s$prior_location == 2))
})

test_that("a small group with no stored prior gets the default prior", {
  skip_if_no_cmdstanr(); skip_on_cran()
  d <- .prep(1); d$samples <- d$samples[seq_len(8), ]
  r <- .fit(d, posterior = TRUE)
  s <- tidy_samples(r)
  expect_true(all(s$prior_source == "default")); expect_true(all(s$prior_sd == 2)); expect_true(any(s$post_status == "ok"))
  expect_equal(r$meta$posterior_rule, curveRcore::POSTERIOR_RULE_VERSION)
})

test_that("a group with no LLOQ gets explicit no_lloq stamps instead of empty columns", {
  mk <- function(n) { s <- data.frame(sampleid = seq_len(n), observed_response_fit = rnorm(n), dilution = 1); list(samples = s) }
  plates <- list(`1` = mk(4), `2` = mk(3))
  r <- curveRbayes:::.add_posterior_columns(plates, NULL, "logistic4", 1:2, c(`1` = NA_real_, `2` = NA_real_), 3.5, TRUE, "constant")
  for (p in r$plates) {
    expect_true(all(curveRcore::posterior_columns()$column %in% names(p$samples)))
    expect_true(all(p$samples$post_status == "no_lloq")); expect_true(all(p$samples$prior_source == "none"))
    expect_true(all(is.na(p$samples$post_q_med))); expect_true(all(p$samples$posterior_rule == curveRcore::POSTERIOR_RULE_VERSION))
  }
  expect_null(r$prior)
})
