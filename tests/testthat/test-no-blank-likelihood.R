# Blanks are QA/plotting data only (same as curveRfreq). They must never enter
# the Stan likelihood: a blank term anchoring the lower asymptote made
# hierarchical fits multimodal when blank wells disagreed (ELISA project 118,
# log response, 28 plates: R-hat >> 1 on every plate).

test_that("no Stan model declares blank data or a blank likelihood", {
  stan_files <- list.files(system.file("stan", package = "curveRbayes"),
                           pattern = "[.]stan$", full.names = TRUE)
  expect_gte(length(stan_files), 5L)
  for (f in stan_files) {
    src <- paste(readLines(f, warn = FALSE), collapse = "\n")
    expect_false(grepl("blank", src, ignore.case = TRUE), info = basename(f))
  }
})

test_that("build_stan_data has no blanks argument", {
  expect_false("blanks" %in% names(formals(build_stan_data)))
})
