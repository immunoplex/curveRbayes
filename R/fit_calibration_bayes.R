# =============================================================================
# fit_calibration_bayes.R — Top-level entry point for Bayesian calibration
#
# Receives ALREADY-PREPROCESSED standards (stacked data frame with curve_id,
# concentration, and response columns on the fitting scale). Fits all
# curve_ids simultaneously via hierarchical Stan models.
#
# Returns a calibration_result_multiplate — one calibration_result per
# curve_id, each with its own grid, samples, and parameter summaries.
# This matches the structure of curveRfreq's output for direct comparison.
#
# Eligibility gating: After LOO-CV selection, assess_model_eligibility()
# (from curveRcore) is applied per model × curve_id.  Only the rel_se and
# dynamic_range gates are active for the Bayesian path (no hard constraint
# bounds, no vcov matrix). A model is globally eligible if it passes on all
# curve_ids.
# =============================================================================


#' Fit Bayesian Hierarchical Calibration Curves
#'
#' Fits a hierarchical Bayesian model to preprocessed standard curve data
#' across one or more curve_ids simultaneously. Returns a
#' `calibration_result_multiplate` with one entry per curve_id, each
#' containing its own grid predictions, sample predictions, and
#' parameter summaries.
#'
#' @param standards Data frame. Preprocessed stacked standard curve data.
#'   Must contain `curve_id`, a response column, and a `concentration`
#'   column — all on the fitting scale.
#' @param samples Data frame or NULL. Stacked sample data with `curve_id`
#'   and the response column (on the raw measurement scale).
#' @param blanks Data frame or NULL. Blank well data with `curve_id` and
#'   the response column (on the fitting scale). Stored in each per-curve
#'   `calibration_result$blanks` slot for QA and plotting only — not used
#'   in fitting (same as curveRfreq). Default NULL.
#' @param response_var Character. Name of the response column.
#' @param model_names Character vector. Models to fit.
#'   Default `c("logistic4", "gompertz4")`.
#' @param is_log_response Logical. Default TRUE.
#' @param is_log_independent Logical. Default TRUE.
#' @param std_curve_conc Numeric. Undiluted standard concentration.
#' @param fixed_a Numeric or NULL. Fixed lower asymptote (fitting scale).
#' @param cv_x_max Numeric. Default 150.
#' @param pcov_threshold Numeric. Percent CV threshold for LLOQ/ULOQ
#'   determination and the dynamic-range eligibility gate. Default 20.
#' @param min_dynamic_range_log10 Numeric. Minimum dynamic range (log10)
#'   for eligibility. Default 0.5.
#' @param max_rel_se Numeric. Maximum relative SE (SD/|mean|) permitted
#'   for any parameter. Default 5.0.
#' @param n_grid Integer. Default 200.
#' @param grid_min_conc Numeric. Default 1e-4.
#' @param grid_max_conc Numeric or NULL.
#' @param chains Integer. Default 4.
#' @param warmup Integer. Default 1000.
#' @param sampling Integer. Default 1000.
#' @param adapt_delta Numeric. Default 0.9.
#' @param seed Integer or NULL.
#' @param n_draws_predict Integer. Number of posterior draws for the
#'   best-model grid and sample predictions. Default 500.
#' @param n_draws_ensemble Integer. Number of posterior draws for
#'   non-best-model precision grids. Default 260.
#' @param compute_all_grids Logical. If TRUE, compute precision
#'   grids for every converged model. Required for eligibility gating
#'   when more than one model is fitted. Default FALSE.
#' @param noise_model Character. Observation-noise model of the likelihood:
#'   `"constant"` (default; one `sigma_obs` on the fitting scale) or
#'   `"add_prop"` (additive + proportional on the raw mean,
#'   \eqn{\sigma^2 = \sigma_{add}^2 + (CV \mu)^2}, converted to the log scale
#'   by the delta method; see [curveRcore::noise_sd()]). `sigma_add` and `cv`
#'   are pooled across the plates of the fit. The same model is injected when
#'   generating the measurement-noise draws of the precision profile and the
#'   samples. `add_prop` suits absorbance (ELISA), where a constant SD on the
#'   raw scale over-weights the top and a constant SD on the log scale
#'   over-weights the bottom.
#' @param response_adjustment List from [curveRcore::compute_response_adjustment()]
#'   (as returned in `preprocess_standards()$response_adjustment`) or NULL.
#'   Applied to the samples so they share the standards' response axis (blank
#'   value, offset for values <= 0); recorded in `meta$response_offset`. NULL
#'   keeps the legacy sample transform.
#' @param use_heteroscedastic_noise Deprecated. The power-of-mean noise term it
#'   enabled was undefined on a log10 response and has been removed; `TRUE` is
#'   mapped to `noise_model = "add_prop"` with a warning.
#' @param include_measurement_error Logical. Default TRUE. Selects the SINGLE
#'   variance definition used by BOTH the precision grid and the per-sample
#'   pcov, so sample points lie on the profile. TRUE injects observation noise
#'   before back-calculation (measurement / CDAN precision — the classical
#'   immunoassay precision profile). FALSE inverts a fixed reference response
#'   across the posterior (curve/parameter uncertainty only). The noise MODEL
#'   used when TRUE is chosen by `noise_model`. See
#'   `predict_bayes.R` and UNDERSTANDING_precision_and_measurement_error.md.
#' @param decision_cutoff Numeric or NULL. Dilution-corrected concentration
#'   for each sample's `p_below_cutoff` (probability its concentration is below
#'   the cutoff). Default NULL: `p_below_cutoff` is `NA`. `p_below_lloq` /
#'   `p_above_uloq` are always computed.
#' @param run_loo Logical or NULL. Default NULL (auto).
#' @param loo_tie_threshold Numeric or NULL. Default 4. LOO tie rule for
#'   model selection: an eligible model within this many elpd of the best
#'   eligible model, or within 2 standard errors of the paired difference, is
#'   tied with it, and the tied model with the fewest parameters is chosen
#'   (see [curveRcore::select_best_eligible()]). Differences in elpd below
#'   about 4 are small and their standard error is unreliable (Sivula et al.
#'   2022). NULL = pick the top elpd (the behaviour before 0.7.0).
#' @param group_scale_rule `"none"` (default) or `"plate_count"`. With
#'   `"plate_count"` the hierarchical group scales depend on the number of plates
#'   in the fit group: 1 plate fits a collapsed model with no group scales,
#'   2 to `group_scale_max_plates` plates shrink the scales of a, d, b and c (log c)
#'   to 0.3 x their prior, more plates use the production model. Fixes the
#'   divergent transitions of small groups (see [group_scale_variant()]).
#' @param group_scale_max_plates Integer. Default 5.
#' @param verbose Logical. Default FALSE.
#'
#' @param posterior Logical. Default FALSE. If TRUE, add prior-based posterior
#'   summaries for the samples (`post_mean`, `post_q_lo`, `post_q_med`, `post_q_hi`,
#'   `post_p_below_lloq`, ...; see [curveRcore::posterior_columns()]) beside the
#'   existing columns, computed once for the fit group by
#'   [curveRcore::posterior_group()]. The prior (a lognormal plus a point mass at
#'   zero) is fitted to the group's own samples, or taken from `posterior_prior`.
#'   Needs `is_log_independent = TRUE` and is not available with
#'   `bayes_single_plate = TRUE`. The prior used is returned in
#'   `meta$posterior_prior`.
#' @param posterior_zero_prob Probability of exactly zero in the prior (fixed;
#'   default 0.05).
#' @param posterior_prior NULL (fit the prior) or a list `location`, `sd`
#'   (log10 of dilution-corrected concentration) to hold fixed (a stored prior).
#' @param posterior_min_samples Fewest samples in the group needed to fit a prior;
#'   below this and without `posterior_prior` the posterior columns are `NA`
#'   with `prior_source = "none"`.
#' @param posterior_fit_noise Logical. Estimate the group noise factor.
#' @param posterior_n_draws Number of curve draws used in the posterior.
#' @return A `calibration_result_multiplate` object (from curveRcore).
#'   Each per-plate `$selection` contains `$assessments`, `$eligible_models`,
#'   and `$fallback` from the eligibility gating. Each per-plate
#'   `calibration_result` carries `$standards` and `$blanks` slots with
#'   the per-curve subsets of the input data.
#'
#' @export
fit_calibration_bayes <- function(standards,
                                  samples = NULL,
                                  blanks  = NULL,
                                  response_var,
                                  model_names = c("logistic4", "gompertz4"),
                                  is_log_response = TRUE,
                                  is_log_independent = TRUE,
                                  std_curve_conc,
                                  fixed_a = NULL,
                                  cv_x_max = 150,
                                  pcov_threshold = 20,
                                  min_dynamic_range_log10 = 0.5,
                                  max_rel_se = 5.0,
                                  n_grid = 200L,
                                  grid_min_conc = 1e-4,
                                  grid_max_conc = NULL,
                                  chains = 4L,
                                  warmup = 1000L,
                                  sampling = 1000L,
                                  adapt_delta = 0.9,
                                  seed = NULL,
                                  threads_per_chain = 1L,
                                  n_draws_predict = 500L,
                                  n_draws_ensemble = 260L,
                                  compute_all_grids = FALSE,
                                  noise_model = "constant",
                                  response_adjustment = NULL,
                                  use_heteroscedastic_noise = NULL,
                                  include_measurement_error = TRUE,
                                  decision_cutoff = NULL,
                                  run_loo = NULL,
                                  persist_draws = FALSE,
                                  bayes_single_plate = FALSE,
                                  loo_tie_threshold = 4,
                                  group_scale_rule = "none",
                                  group_scale_max_plates = 5L,
                                  posterior = FALSE,
                                  posterior_zero_prob = 0.05,
                                  posterior_prior = NULL,
                                  posterior_min_samples = 20L,
                                  posterior_fit_noise = TRUE,
                                  posterior_n_draws = 300L,
                                  verbose = FALSE) {

  # ── 1. Validate inputs ── (unchanged)
  if (!("curve_id" %in% names(standards)))
    stop("standards must contain a 'curve_id' column")
  if (!(response_var %in% names(standards)))
    stop("response_var '", response_var, "' not found in standards")
  if (!("concentration" %in% names(standards)))
    stop("standards must contain a 'concentration' column (preprocessed)")
  if (!is.null(samples) && !("curve_id" %in% names(samples)))
    stop("samples must contain a 'curve_id' column when provided")
  if (!is.null(blanks)) {
    if (!("curve_id" %in% names(blanks)))
      stop("blanks must contain a 'curve_id' column when provided")
    if (!(response_var %in% names(blanks)))
      stop("response_var '", response_var, "' not found in blanks")
  }

  if (isTRUE(use_heteroscedastic_noise)) {
    warning("use_heteroscedastic_noise is deprecated (the power-of-mean term was ",
            "removed); using noise_model = \"add_prop\"", call. = FALSE)
    noise_model <- "add_prop"
  }
  noise_model <- curveRcore::check_noise_model(noise_model)

  if (isTRUE(posterior)) {
    if (isTRUE(bayes_single_plate))
      stop("posterior = TRUE is not available with bayes_single_plate = TRUE ",
           "(the prior is fitted on the whole fit group).")
    if (!isTRUE(is_log_independent))
      stop("posterior = TRUE needs is_log_independent = TRUE.")
  }

  # ── 1b. Bayesian single-plate (unpooled) mode ──────────────────────────────
  # When enabled, fit each plate independently (N_plates = 1, no cross-plate
  # pooling) by recursing per curve_id, then merge into one multiplate result.
  # Reuses the whole normal path (each recursion is a plain N_plates=1 fit);
  # no Stan change. Each single-curve fit's population slot (its own group
  # scalars under the hyperprior) is moved onto that plate's result.
  if (isTRUE(bayes_single_plate)) {
    sp_curve_ids <- sort(unique(standards$curve_id))
    if (length(sp_curve_ids) > 1L) {
      sp_plates <- list()
      for (cid in sp_curve_ids) {
        ck     <- as.character(cid)
        s_i    <- standards[as.character(standards$curve_id) == ck, , drop = FALSE]
        samp_i <- if (!is.null(samples)) samples[as.character(samples$curve_id) == ck, , drop = FALSE] else NULL
        blk_i  <- if (!is.null(blanks))  blanks[as.character(blanks$curve_id)  == ck, , drop = FALSE] else NULL
        if (!is.null(samp_i) && nrow(samp_i) == 0L) samp_i <- NULL
        if (!is.null(blk_i)  && nrow(blk_i)  == 0L) blk_i  <- NULL

        r_i <- fit_calibration_bayes(
          standards = s_i, samples = samp_i, blanks = blk_i,
          response_var = response_var, model_names = model_names,
          is_log_response = is_log_response, is_log_independent = is_log_independent,
          std_curve_conc = std_curve_conc, fixed_a = fixed_a, cv_x_max = cv_x_max,
          pcov_threshold = pcov_threshold,
          min_dynamic_range_log10 = min_dynamic_range_log10, max_rel_se = max_rel_se,
          n_grid = n_grid, grid_min_conc = grid_min_conc, grid_max_conc = grid_max_conc,
          chains = chains, warmup = warmup, sampling = sampling,
          adapt_delta = adapt_delta, seed = seed,
          n_draws_predict = n_draws_predict, n_draws_ensemble = n_draws_ensemble,
          compute_all_grids = compute_all_grids,
          noise_model = noise_model,
          response_adjustment = response_adjustment,
          include_measurement_error = include_measurement_error,
          decision_cutoff = decision_cutoff,
          run_loo = run_loo, persist_draws = persist_draws,
          bayes_single_plate = FALSE,          # each recursion is a plain N_plates=1 fit
          loo_tie_threshold = loo_tie_threshold,
          group_scale_rule = group_scale_rule,
          group_scale_max_plates = group_scale_max_plates,
          verbose = verbose
        )
        pcid <- names(r_i$plates)[1]            # 1-plate result; move population onto the plate
        cr_i <- r_i$plates[[pcid]]
        cr_i$population <- r_i$population
        sp_plates[[pcid]] <- cr_i
      }
      sp_meta <- list(
        method = "bayesian", package = "curveRbayes",
        curve_ids = sp_curve_ids, n_curves = length(sp_curve_ids),
        response_var = response_var,
        is_log_response = is_log_response, is_log_independent = is_log_independent,
        best_model = NA_character_, fit_mode = "single_plate",
        timestamp = Sys.time()
      )
      return(curveRcore::new_calibration_result_multiplate(
        meta = sp_meta, plates = sp_plates, population = NULL))
    }
    # n_curves == 1: fall through to the normal path (already a single plate).
  }

  # ── 2. Resolve effective models ── (unchanged)
  if (is_log_independent)
    model_names <- setdiff(model_names, "loglogistic4")
  if (length(model_names) == 0)
    stop("No models to fit after resolving redundant parameterisations")
  if (is.null(run_loo)) run_loo <- length(model_names) > 1

  # When more than one model is fitted, eligibility gating needs per-model
  # CDAN grids. Force compute_all_grids when eligibility gating is needed.
  if (length(model_names) > 1 && !compute_all_grids) {
    compute_all_grids <- TRUE
    if (verbose)
      message("[fit_calibration_bayes] compute_all_grids forced TRUE ",
              "for eligibility gating across ", length(model_names), " models")
  }

  # ── 3. Discover curve_ids and build mapping ── (unchanged)
  curve_ids    <- sort(unique(standards$curve_id))
  n_curves     <- length(curve_ids)
  curve_id_map <- stats::setNames(seq_len(n_curves), as.character(curve_ids))

  # ── 4. Fit each model family ── (unchanged)
  bayes_fits <- list()

  for (fam in model_names) {
    if (verbose) message("\n\u2500\u2500 Fitting ", fam, " \u2500\u2500")

    priors <- compute_dynamic_priors(
      data              = standards,
      response_variable = response_var,
      fixed_a           = fixed_a,
      model_family      = fam,
      is_log_response   = is_log_response
    )

    sdata <- build_stan_data(
      standards         = standards,
      response_variable = response_var,
      priors            = priors,
      model_family      = fam,
      curve_id_map      = curve_id_map,
      noise_model       = noise_model,
      is_log_response   = is_log_response
    )

    bayes_fits[[fam]] <- fit_bayes_single(
        threads_per_chain = threads_per_chain,
      sdata, model_family = fam,
      chains = chains, warmup = warmup, sampling = sampling,
      adapt_delta = adapt_delta, seed = seed,
      group_scale_rule = group_scale_rule,
      group_scale_max_plates = group_scale_max_plates,
      verbose = verbose
    )
  }

  # ── 5. LOO-CV ranking — unchanged, always computed when > 1 model ──
  if (run_loo && length(bayes_fits) > 1) {
    loo_selection <- compare_models_loo(bayes_fits)
  } else {
    best_loo <- names(bayes_fits)[1]
    loo_selection <- list(
      best_model_name = best_loo,
      criterion       = if (length(bayes_fits) == 1) "single_model" else "LOO",
      loo_results     = NULL,
      comparison      = NULL,
      weights         = NULL
    )
  }

  # LOO ranking scores for select_best_eligible():
  # elpd_loo — higher is better.
  loo_scores <- if (!is.null(loo_selection$loo_results)) {
    vapply(names(bayes_fits), function(nm) {
      lo <- loo_selection$loo_results[[nm]]
      if (is.null(lo)) return(NA_real_)
      tryCatch(lo$estimates["elpd_loo", "Estimate"], error = function(e) NA_real_)
    }, numeric(1))
  } else {
    # Single model or no LOO: use 0 as a placeholder score
    stats::setNames(rep(0, length(bayes_fits)), names(bayes_fits))
  }

  # ── 6. Build shared ensemble output ── (unchanged structure)
  ensemble_out <- lapply(bayes_fits, function(bf) {
    params_all <- lapply(seq_len(n_curves), function(idx) {
      extract_curve_params(bf, curve_idx = idx)
    })
    names(params_all) <- as.character(curve_ids)
    list(
      model_name = bf$model_family,
      converged  = TRUE,
      n_curves   = n_curves,
      parameters = params_all,
      fit_stats  = list(
        n_divergent     = bf$diagnostics$num_divergent,
        n_max_treedepth = bf$diagnostics$num_max_treedepth,
        ebfmi           = bf$diagnostics$ebfmi
      ),
      raw_fit = bf
    )
  })

  # ── 6a. Per-model CDAN grids ──────────────────────────────────────────────
  # Grids indexed by [fam][[curve_idx]].  Best model always computed at full
  # n_draws_predict resolution; non-best at n_draws_ensemble resolution.
  #
  # compute_all_grids is TRUE whenever > 1 model is fitted (forced above),
  # so the eligibility gate always has pcov profiles to work with.

  best_name_loo <- loo_selection$best_model_name
  ensemble_grids <- list()   # [fam][[idx]] -> grid

  for (fam in names(bayes_fits)) {
    bf           <- bayes_fits[[fam]]
    n_draws_use  <- if (fam == best_name_loo) n_draws_predict else n_draws_ensemble
    ensemble_grids[[fam]] <- vector("list", n_curves)

    for (idx in seq_len(n_curves)) {
      base_g <- curveRcore::generate_prediction_grid(
        std_curve_conc     = std_curve_conc,
        n_grid             = n_grid,
        grid_min_conc      = grid_min_conc,
        grid_max_conc      = grid_max_conc,
        is_log_independent = is_log_independent
      )
      ensemble_grids[[fam]][[idx]] <- predict_grid_bayes(
        base_g, bf, curve_idx = idx,
        n_draws  = n_draws_use,
        cv_x_max = cv_x_max,
        pcov_threshold = pcov_threshold,
        is_log_x = is_log_independent,
        is_log_response = is_log_response,
        include_measurement_error = include_measurement_error,
        seed = seed
      )
    }

    if (verbose)
      message(sprintf("  [grids] %s (%d draws)", fam, n_draws_use))
  }

  # ── 5b. Per-curve eligibility assessment ───────────────────────────────────
  # For Bayesian models, constraints = NULL and vcov_matrix = NULL, so only
  # the rel_se and dynamic_range gates fire.
  #
  # A model is globally eligible if it passes all gates on ALL curve_ids.
  # The per-curve assessments are stored for reporting.

  # assessments_by_model[[fam]][[cid]] = assess_model_eligibility() output
  assessments_by_model <- lapply(names(bayes_fits), function(fam) {
    per_curve <- lapply(seq_len(n_curves), function(idx) {
      cid <- as.character(curve_ids[idx])

      # Parameters for this curve from the ensemble
      params_df <- ensemble_out[[fam]]$parameters[[cid]]

      # Rename 'mean' -> 'mean', 'sd' -> 'sd' (already correct in Bayesian output)
      # assess_model_eligibility() accepts 'mean' + 'sd' columns directly.

      g        <- ensemble_grids[[fam]][[idx]]
      pcov_vec <- if (!is.null(g)) g$pcov else NULL
      grid_x   <- if (!is.null(g)) g$log10_concentration else NULL

      curveRcore::assess_model_eligibility(
        model_name              = fam,
        parameters              = params_df,
        constraints             = NULL,      # Bayesian: priors are soft, no hard bounds
        pcov_profile            = pcov_vec,
        grid_x                  = grid_x,
        pcov_threshold          = pcov_threshold,
        bound_tol               = 1e-4,      # not used when constraints = NULL
        max_rel_se              = max_rel_se,
        min_dynamic_range_log10 = min_dynamic_range_log10,
        vcov_matrix             = NULL       # Bayesian: posterior handles this
      )
    })
    names(per_curve) <- as.character(curve_ids)
    per_curve
  })
  names(assessments_by_model) <- names(bayes_fits)

  # Global eligibility: a model must pass all gates on all curve_ids
  globally_eligible <- vapply(names(bayes_fits), function(fam) {
    all(vapply(assessments_by_model[[fam]],
               function(a) isTRUE(a$eligible), logical(1)))
  }, logical(1))

  if (verbose) {
    for (fam in names(globally_eligible)) {
      status <- if (globally_eligible[fam]) "\u2713 eligible" else "\u2717 ineligible"
      message(sprintf("  [eligibility] %-14s %s", fam, status))
    }
  }

  # Build an assessments list for select_best_eligible() — one entry per model,
  # summarising global eligibility.  Use the median dynamic range across
  # curve_ids as the summary metric for the fallback tie-breaker.
  assessments_global <- lapply(names(bayes_fits), function(fam) {
    per_curve    <- assessments_by_model[[fam]]
    is_elig      <- globally_eligible[[fam]]

    dr_vals <- vapply(per_curve, function(a) {
      v <- a$dynamic_range_log10
      if (is.null(v) || !is.finite(v)) 0 else v
    }, numeric(1))

    # Aggregate gate failures across curves for the fallback reason
    all_gates <- do.call(rbind, lapply(per_curve, function(a) a$gates))

    list(
      model_name          = fam,
      eligible            = is_elig,
      gates               = all_gates,
      dynamic_range_log10 = stats::median(dr_vals),
      lloq                = stats::median(vapply(per_curve,
                                          function(a) a$lloq %||% NA_real_,
                                          numeric(1)), na.rm = TRUE),
      uloq                = stats::median(vapply(per_curve,
                                          function(a) a$uloq %||% NA_real_,
                                          numeric(1)), na.rm = TRUE)
    )
  })
  names(assessments_global) <- names(bayes_fits)

  # ── 5b+. Attach shape-LOQ to each per-curve assessment ─────────────────────
  for (fam in names(assessments_by_model)) {
    for (idx in seq_len(n_curves)) {
      cid <- as.character(curve_ids[idx])
      g   <- ensemble_grids[[fam]][[idx]]
      if (!is.null(g) && "d2y_dx2" %in% names(g)) {
        shape_loq <- curveRcore::compute_shape_loq_from_grid(g)
        assessments_by_model[[fam]][[cid]] <- c(
          assessments_by_model[[fam]][[cid]], shape_loq)
      }
    }
  }

  # ── 5c. Eligible model selection ──────────────────────────────────────────
  # Tie rule: LOO scores that are not resolved from the best (within
  # loo_tie_threshold elpd, or within 2 SE of the paired difference from the
  # pointwise elpd) are virtual ties; the simplest tied model is chosen, so
  # Monte Carlo noise does not pick between near-equal models.
  loo_pointwise <- if (!is.null(loo_selection$loo_results))
    lapply(loo_selection$loo_results, function(lo)
      tryCatch(as.numeric(lo$pointwise[, "elpd_loo"]), error = function(e) NULL))
  else NULL
  eligible_selection <- curveRcore::select_best_eligible(
    assessments      = assessments_global,
    ranking_scores   = loo_scores,
    criterion        = paste0(loo_selection$criterion, "+eligibility"),
    higher_is_better = TRUE,   # LOO elpd: higher is better
    tie_threshold    = if (!is.null(loo_selection$loo_results)) loo_tie_threshold else NULL,
    tie_pointwise    = loo_pointwise
  )
  if (isTRUE(verbose) && !is.null(eligible_selection$tie_table) &&
      !identical(eligible_selection$best_model_name, eligible_selection$best_by_score))
    message(sprintf("  [selection] LOO tie: %s chosen over %s (simpler, elpd gap %.2f)",
                    eligible_selection$best_model_name, eligible_selection$best_by_score,
                    with(eligible_selection$tie_table,
                         gap[model_name == eligible_selection$best_model_name])))

  # Preserve the LOO comparison and weights for downstream auditability
  eligible_selection$loo_comparison <- loo_selection$comparison
  eligible_selection$loo_weights    <- loo_selection$weights

  best_name <- eligible_selection$best_model_name
  best_fit  <- bayes_fits[[best_name]]

  if (verbose && !is.na(best_name)) {
    fb_tag <- if (isTRUE(eligible_selection$fallback)) " [fallback]" else ""
    message(sprintf("  [selection] best = %s%s", best_name, fb_tag))
  }

  # ── 7. Build per-curve_id results ─────────────────────────────────────────
  plates <- list()

  for (idx in seq_len(n_curves)) {
    cid <- as.character(curve_ids[idx])

    # Best-model grid: already computed in Section 6a at full resolution
    grid <- ensemble_grids[[best_name]][[idx]]

    # Sample predictions (best model only)
    samples_out <- NULL
    if (!is.null(samples)) {
      this_samp <- samples[as.character(samples$curve_id) == cid, , drop = FALSE]
      if (nrow(this_samp) > 0) {
        samples_out <- predict_samples_bayes(
          this_samp, best_fit, curve_idx = idx,
          response_variable = response_var,
          is_log_response   = is_log_response,
          n_draws  = n_draws_predict,
          cv_x_max = cv_x_max,
          pcov_threshold = pcov_threshold,
          is_log_x = is_log_independent,
          include_measurement_error = include_measurement_error,
          lloq_log10 = assessments_by_model[[best_name]][[cid]]$lloq %||% NA_real_,
          uloq_log10 = assessments_by_model[[best_name]][[cid]]$uloq %||% NA_real_,
          decision_cutoff = decision_cutoff,
          response_adjustment = response_adjustment,
          seed = seed
        )
      }
    }

    # Per-curve ensemble: parameters + per-model grid + eligibility
    curve_ensemble <- lapply(names(ensemble_out), function(fam) {
      ens <- ensemble_out[[fam]]
      cp  <- ens$parameters[[cid]]

      entry <- list(
        model_name  = ens$model_name,
        converged   = ens$converged,
        parameters  = cp,
        fit_stats   = ens$fit_stats,
        raw_fit     = ens$raw_fit,
        eligibility = assessments_by_model[[fam]][[cid]]
      )

      # Attach per-model grid (best model at full resolution; others at ensemble)
      entry$grid <- ensemble_grids[[fam]][[idx]]

      # Per-plate posterior draws for the SELECTED model only (calib_draws,
      # param_scope = "curve"); emitted only when persist_draws is on.
      if (isTRUE(persist_draws) && identical(fam, best_name))
        entry$draws <- extract_curve_draws(bayes_fits[[fam]], idx)

      entry
    })
    names(curve_ensemble) <- names(ensemble_out)

    # Per-plate selection = eligible_selection with per-curve assessments
    plate_selection <- eligible_selection
    plate_selection$assessments_by_curve <- assessments_by_model

    # ── Subset standards and blanks to this curve_id ──
    standards_this <- standards[as.character(standards$curve_id) == cid, ,
                                 drop = FALSE]
    blanks_this <- if (!is.null(blanks))
      blanks[as.character(blanks$curve_id) == cid, , drop = FALSE]
    else NULL
    # Treat empty blanks subset as NULL for clean slot storage
    if (!is.null(blanks_this) && nrow(blanks_this) == 0L) blanks_this <- NULL

    # Build calibration_result for this curve_id
    meta <- list(
      method             = "bayesian",
      package            = "curveRbayes",
      version            = as.character(utils::packageVersion("curveRbayes")),
      timestamp          = Sys.time(),
      curve_id           = cid,
      response_var       = response_var,
      independent_var    = "concentration",
      is_log_response    = is_log_response,
      is_log_independent = is_log_independent,
      n_curves           = n_curves,
      n_standards        = nrow(standards_this),
      n_blanks           = if (!is.null(blanks_this)) nrow(blanks_this) else 0L,
      n_samples          = if (!is.null(samples_out)) nrow(samples_out) else 0L,
      chains             = chains,
      warmup             = warmup,
      sampling           = sampling,
      adapt_delta        = adapt_delta,
      group_scale_rule   = group_scale_rule,
      group_scale_variant = best_fit$group_scale_variant %||% "production",
      seed               = seed,
      compute_all_grids  = compute_all_grids,
      noise_model        = noise_model,
      response_offset    = response_adjustment$offset %||% 0,
      include_measurement_error = include_measurement_error,
      n_draws_predict    = n_draws_predict,
      n_draws_ensemble   = n_draws_ensemble,
      pcov_threshold     = pcov_threshold,
      decision_cutoff    = decision_cutoff
    )

    cr <- curveRcore::new_calibration_result(
      meta      = meta,
      ensemble  = curve_ensemble,
      selection = plate_selection,
      grid      = grid,
      samples   = samples_out,
      standards = standards_this,
      blanks    = blanks_this
    )

    # Detection limits (LODs, MDC, RDL) for the best eligible model
    cr <- curveRcore::compute_detection_limits(cr, verbose = verbose)

    plates[[cid]] <- cr
  }

  # ── 7b. Prior-based posterior for samples (opt-in), once per fit group ─────
  posterior_prior_used <- NULL
  if (isTRUE(posterior) && !is.na(best_name) && !is.null(best_fit)) {
    lq_by <- vapply(names(plates), function(cid)
      assessments_by_model[[best_name]][[cid]]$lloq %||% NA_real_, numeric(1))
    top <- suppressWarnings(max(standards$concentration[is.finite(standards$concentration)]))
    pr <- .add_posterior_columns(plates, best_fit, best_name, curve_ids, lq_by, top,
            is_log_response, noise_model, zero_prob = posterior_zero_prob,
            prior = posterior_prior, min_samples = posterior_min_samples,
            fit_noise = posterior_fit_noise, n_draws = posterior_n_draws,
            seed = seed %||% 1L)
    plates <- pr$plates; posterior_prior_used <- pr$prior
  }

  # ── 8. Build multiplate result ── (updated meta)
  multi_meta <- list(
    method             = "bayesian",
    package            = "curveRbayes",
    curve_ids          = curve_ids,
    n_curves           = n_curves,
    response_var       = response_var,
    is_log_response    = is_log_response,
    is_log_independent = is_log_independent,
    best_model         = best_name,
    selection          = eligible_selection,
    compute_all_grids  = compute_all_grids,
    noise_model        = noise_model,
    response_offset    = response_adjustment$offset %||% 0,
    response_adjustment = response_adjustment,
    include_measurement_error = include_measurement_error,
    pcov_threshold     = pcov_threshold,
    decision_cutoff    = decision_cutoff,
    group_scale_rule   = group_scale_rule,
    group_scale_variant = best_fit$group_scale_variant %||% "production",
    posterior          = isTRUE(posterior),
    posterior_rule     = if (isTRUE(posterior)) curveRcore::POSTERIOR_RULE_VERSION else NULL,
    posterior_prior    = posterior_prior_used,
    timestamp          = Sys.time()
  )

  # ── 8b. Population/noise params + fit diagnostics for the SELECTED model ────
  # Group-level scalars of the pooled hierarchy (mu_*, sigma_*, sigma_obs, nu,
  # sigma_add, cv, ...), the selected model's sampler diagnostics, and — gated by
  # persist_draws — the population draw vectors. Populates the curveRcore
  # `population` slot; the worker flattens it to calib_hyperparam / calib_draws /
  # calib_fit_diag via tidy_hyperparam() / tidy_draws() / tidy_fit_diag().
  population <- NULL
  if (!is.na(best_name) && !is.null(best_fit)) {
    fd <- extract_fit_diag(best_fit)
    fd$converged <- isTRUE(ensemble_out[[best_name]]$converged)
    population <- list(
      params     = extract_population_summary(best_fit),
      fit_diag   = fd,
      model_name = best_name
    )
    if (isTRUE(persist_draws))
      population$draws <- extract_population_draws(best_fit)
  }

  curveRcore::new_calibration_result_multiplate(
    meta       = multi_meta,
    plates     = plates,
    population = population
  )
}
