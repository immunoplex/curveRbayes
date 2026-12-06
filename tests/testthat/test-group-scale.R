# test-group-scale.R -- the plate-count rule for the hierarchical group scales.
# 1 plate: collapsed model (no group scales); 2-5 plates: medium scales; else production.
library(curveRcore)

skip_if_no_cmdstanr <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) skip("cmdstanr not available")
  tryCatch(cmdstanr::cmdstan_path(), error = function(e) skip("CmdStan not installed"))
}
fams <- c("logistic4", "logistic5", "loglogistic4", "loglogistic5", "gompertz4")

test_that("group_scale_variant maps plate counts to forms", {
  expect_identical(group_scale_variant(1, "plate_count"), "collapsed")
  expect_identical(group_scale_variant(2, "plate_count"), "medium")
  expect_identical(group_scale_variant(5, "plate_count"), "medium")
  expect_identical(group_scale_variant(6, "plate_count"), "production")
  expect_identical(group_scale_variant(20, "plate_count"), "production")
  expect_identical(group_scale_variant(4, "plate_count", max_plates = 3L), "production")
  for (n in c(1, 3, 6)) expect_identical(group_scale_variant(n, "none"), "production")
  expect_identical(group_scale_variant(NA, "plate_count"), "production")
  expect_error(group_scale_variant(2, "bogus"))
})

test_that("every family ships a collapsed and a medium Stan file", {
  for (f in fams) for (v in c("production", "collapsed", "medium"))
    expect_true(file.exists(stan_model_path(f, v)), info = paste(f, v))
})

test_that("collapsed files have no group scales and medium files shrink only a, d, b, c", {
  for (f in fams) {
    col <- readLines(stan_model_path(f, "collapsed")); med <- readLines(stan_model_path(f, "medium"))
    prod <- readLines(stan_model_path(f, "production"))
    # no free group scale and no raw offsets as parameters; kept as zero outputs
    pblock <- col[seq(grep("^parameters", col), grep("^transformed parameters", col))]
    expect_false(any(grepl("real<lower=0> sigma_(a|d|log_b|c|log_c|log_g);", pblock, fixed = FALSE)), info = f)
    expect_false(any(grepl("raw_[a-z_]+ ~ std_normal", col)), info = f)
    expect_true(any(grepl("real sigma_a = 0;", col, fixed = TRUE)), info = f)
    # medium: no half-Cauchy left on a, d, c; log b / log c use normal(0, 0.15)
    expect_false(any(grepl("sigma_a ~ cauchy|sigma_d ~ cauchy|sigma_c ~ cauchy|sigma_log_b ~ cauchy|sigma_log_c ~ cauchy", med)), info = f)
    expect_true(any(grepl("sigma_a ~ normal(0, prior_a_sigma * 0.3);", med, fixed = TRUE)), info = f)
    # the asymmetry scale is untouched
    if (f %in% c("logistic5", "loglogistic5"))
      expect_true(any(grepl("sigma_log_g ~ normal(0, prior_log_g_plate_sd);", med, fixed = TRUE)), info = f)
    # same data block (so the same stan_data list fits every form)
    d <- function(x) x[seq(grep("^data", x), grep("^parameters", x) - 1)]
    expect_identical(d(col), d(prod), info = f); expect_identical(d(med), d(prod), info = f)
  }
})

test_that("variants compile for all families", {
  skip_if_no_cmdstanr(); skip_on_cran()
  for (f in fams) for (v in c("collapsed", "medium"))
    expect_true(inherits(compile_stan_model(f, v), "CmdStanModel"), info = paste(f, v))
})

data("bead_assay_example", package = "curveRcore")
.prep <- function(ids) {
  s <- bead_assay_example$standards[bead_assay_example$standards$curve_id %in% ids, ]
  p <- curveRcore::preprocess_standards(data = s, antigen_settings = list(standard_curve_concentration = 10000),
    response_variable = "mfi", independent_variable = "concentration", is_log_response = TRUE, is_log_independent = TRUE, apply_prozone = TRUE)
  list(standards = p$data, samples = bead_assay_example$samples[bead_assay_example$samples$curve_id %in% ids, ])
}

test_that("plate_count rule picks collapsed for 1 plate and medium for 3, and records it", {
  skip_if_no_cmdstanr(); skip_on_cran()
  one <- .prep(1); three <- .prep(c(1, 2, 3))
  fit <- function(d, rule) fit_calibration_bayes(standards = d$standards, samples = d$samples, response_var = "mfi", model_names = "logistic4",
    is_log_response = TRUE, is_log_independent = TRUE, std_curve_conc = 10000, chains = 2, warmup = 300, sampling = 300, seed = 1,
    group_scale_rule = rule, verbose = FALSE)
  r1 <- fit(one, "plate_count"); r3 <- fit(three, "plate_count"); r0 <- fit(one, "none")
  expect_identical(r1$meta$group_scale_variant, "collapsed"); expect_identical(r3$meta$group_scale_variant, "medium")
  expect_identical(r0$meta$group_scale_variant, "production"); expect_identical(r1$meta$group_scale_rule, "plate_count")
  expect_s3_class(r1, "calibration_result_multiplate"); expect_true(nrow(r1$plates[[1]]$grid) > 0)
  pp <- r1$population$params                               # collapsed: scales recorded as 0
  expect_equal(pp$estimate[pp$term == "sigma_a"], 0)
  pp3 <- r3$population$params; expect_gt(pp3$estimate[pp3$term == "sigma_a"], 0)
  expect_true(is.finite(r1$plates[[1]]$samples$conc_q_med[1]) || is.na(r1$plates[[1]]$samples$conc_q_med[1]))
})
