# =============================================================================
# posterior_bayes.R -- prior-based posterior summaries for samples (opt-in)
#
# Calls curveRcore::posterior_group() once per fit group, after the per-plate
# sample predictions, with the draws of the selected model. Adds the columns
# listed by curveRcore::posterior_columns() to each plate's `samples`; the
# existing columns are not changed. Design and evidence:
# dev/curve_ends_guides/PLAN_posterior_implementation_2026-12-07.md in i-spi-refactor.
# =============================================================================

#' Add prior-based posterior columns to the samples of a fit group
#'
#' @param plates Named list of `calibration_result` objects (one per curve_id).
#' @param bayes_fit Selected model's fit ([fit_bayes_single()] output).
#' @param model_name Selected model family.
#' @param curve_ids Curve ids in Stan order (index = position).
#' @param lloq_log10 Named numeric, log10 LLOQ per curve_id for the selected model.
#' @param top_log10 Log10 of the highest standard concentration.
#' @param is_log_response,noise_model Fit settings.
#' @param zero_prob,prior,min_samples,fit_noise,n_draws,seed See [fit_calibration_bayes()].
#' @return List: `plates` (with columns added) and `prior` (the prior used, or NULL).
#' @keywords internal
.add_posterior_columns <- function(plates, bayes_fit, model_name, curve_ids, lloq_log10,
                                   top_log10, is_log_response, noise_model,
                                   zero_prob = 0.05, prior = NULL, min_samples = 20L,
                                   fit_noise = TRUE, n_draws = 300L, seed = 1L) {
  has <- vapply(names(plates), function(cid) {
    s <- plates[[cid]]$samples; !is.null(s) && nrow(s) > 0L && "observed_response_fit" %in% names(s)
  }, logical(1))
  if (!any(has)) return(list(plates = plates, prior = NULL))
  lq <- stats::median(lloq_log10[names(plates)[has]], na.rm = TRUE)
  if (!is.finite(lq) || !is.finite(top_log10)) {
    # No LLOQ for the selected model (the precision profile never meets the CV gate) or no top
    # standard: the grid has no floor. Say so in every row instead of leaving the columns empty.
    message("posterior: no finite LLOQ or top standard in this fit group; rows get post_status = 'no_lloq'.")
    for (cid in names(plates)[has]) {
      s <- plates[[cid]]$samples; n <- nrow(s); na <- rep(NA_real_, n)
      plates[[cid]]$samples <- cbind(s, data.frame(
        post_mean = na, post_mean_below_lloq = na, post_q_lo = na, post_q_med = na, post_q_hi = na,
        post_p_below_lloq = na, post_status = rep("no_lloq", n), prior_source = rep("none", n),
        prior_location = na, prior_sd = na, prior_zero_prob = na, noise_factor = na,
        posterior_rule = rep(curveRcore::POSTERIOR_RULE_VERSION, n), stringsAsFactors = FALSE))
    }
    return(list(plates = plates, prior = NULL))
  }
  grid <- curveRcore::posterior_grid(lq, top_log10)
  nz   <- .noise_draws(bayes_fit, is_log_response)
  pop  <- list(sigma_obs = nz$sigma_obs, sigma_add = nz$sigma_add, cv = nz$cv,
               nu = as.numeric(bayes_fit$draws[["nu"]]))
  cids <- names(plates)[has]
  pl <- lapply(cids, function(cid) {
    s <- plates[[cid]]$samples
    list(y = s$observed_response_fit,
         dilution = if ("dilution" %in% names(s)) s$dilution else rep(1, nrow(s)),
         draws = extract_curve_draws(bayes_fit, match(cid, as.character(curve_ids))))
  })
  r <- curveRcore::posterior_group(pl, pop, model_name, grid, noise_model = noise_model,
         is_log_response = is_log_response, zero_prob = zero_prob, prior = prior,
         min_samples = min_samples, n_draws = n_draws, fit_noise = fit_noise, seed = seed)
  for (j in seq_along(cids)) {
    s <- plates[[cids[j]]]$samples
    plates[[cids[j]]]$samples <- cbind(s, r$samples[[j]])
  }
  list(plates = plates, prior = r$prior)
}
