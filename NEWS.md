# curveRbayes 0.9.2

* Requires curveRcore >= 0.14.1 (bounded prior fit, rule post-1.2). With `posterior = TRUE`, a fit group whose selected model has no LLOQ (the precision profile never meets the CV gate) now gets `post_status = "no_lloq"`, `prior_source = "none"` and `NA` posterior values in every sample row, with a message in the log. Before, the group was skipped with a warning and its rows had no posterior columns at all (26 of 136 fit groups of project 50 in the first run).

# curveRbayes 0.9.1

* Requires curveRcore >= 0.14.0. With `posterior = TRUE`, a fit group with no stored prior (`posterior_prior = NULL`) and fewer than `posterior_min_samples` (20) usable samples now gets the wide default prior of `curveRcore::posterior_default_prior()` (location = LLOQ + 0.65, SD 2.0, log10; 5% at zero) with `prior_source = "default"`, instead of `prior_source = "none"` and no prior-based values. A group with enough samples still fits its own prior and a stored prior still wins. Evidence: `dev/curve_ends_guides/FINDINGS_fallback_prior_2026-12-07.md` in the I-SPI refactor repository.

# curveRbayes 0.9.0

* **Prior-based posterior for samples (opt-in).** New argument `posterior = TRUE`
  on `fit_calibration_bayes()` calls `curveRcore::posterior_group()` once for the
  fit group, after the per-plate sample predictions, using the draws of the
  selected model, and adds the columns of `curveRcore::posterior_columns()`
  (`post_mean`, `post_mean_below_lloq`, `post_q_lo`, `post_q_med`, `post_q_hi`,
  `post_p_below_lloq`, `post_status`, `prior_source`, `prior_location`,
  `prior_sd`, `prior_zero_prob`, `noise_factor`, `posterior_rule`) to each plate's
  `samples`, beside the existing columns, which are unchanged. The prior (a
  lognormal plus a fixed point mass at zero, default 5%) is fitted to the group's
  own samples, or held fixed from `posterior_prior` (a stored record); with fewer
  than `posterior_min_samples` samples (default 20) and no stored prior the
  columns are `NA` with `prior_source = "none"`. A group noise factor widens the
  intervals when the samples are noisier than the standards. The prior used is in
  `meta$posterior_prior`, the rule version in `meta$posterior_rule`. Not available
  with `bayes_single_plate = TRUE` and needs `is_log_independent = TRUE`. Default
  `posterior = FALSE` changes nothing. Requires curveRcore >= 0.13.0.
* Evidence: `dev/curve_ends_guides/PLAN_posterior_implementation_2026-12-07.md`
  in the I-SPI refactor repository.

# curveRbayes 0.8.0

* **Plate-count rule for the hierarchical group scales (opt-in).** New arguments
  `group_scale_rule` (`"none"` default, or `"plate_count"`) and
  `group_scale_max_plates` (default 5) on `fit_calibration_bayes()` and
  `fit_bayes_single()`; new `group_scale_variant()` and a `variant` argument on
  `compile_stan_model()` / `stan_model_path()`. With `"plate_count"` the form of
  the hierarchy depends on the fit group's size: **1 plate** fits a collapsed
  model with no plate-level scales (the plate's curve is the group mean, whose
  prior is widened to the marginal SD); **2 to 5 plates** shrink the scales of
  a, d, b and c (log c) to 0.3 x their production prior (log b and log c:
  normal(0, 0.15)) and leave the asymmetry scale of the five-parameter families
  as it was; **6 or more plates** use the production model. The default `"none"`
  changes nothing. The form used is recorded in the result
  (`meta$group_scale_rule`, `meta$group_scale_variant`). Ten new Stan files
  (`hierarchical_<family>_collapsed.stan`, `_medium.stan`) are generated from the
  production files by `data-raw/make_group_scale_variants.R`.
* Why: with one plate the group scales cannot be identified and form a funnel
  with the plate offsets. In simulation (logistic4, 60 one-plate groups) 59 of 60
  production fits had divergent transitions (median 10.5) and took 48 s; the
  collapsed model had none and took 3.2 s, with the same 95% interval coverage
  (94.0% against 93.9%) and the same median (0.002 log10). At 2 to 5 plates
  (160 fits) the medium form removed all divergences (production: 10 and 14 of 20
  fits at 2 plates at the usual and a doubled plate spread, 1 and 7 of 20 at 5 plates), with
  coverage within 0.7 points. Across logistic5, loglogistic4, loglogistic5 and
  gompertz4 (700 fits), divergent fits fell from 117 of 280 to 7 of 280.
  Remaining: one-plate logistic5 and loglogistic5 groups still diverge in 2 and
  1 of 10 fits (the asymmetry parameter itself is not identified by one plate).
  Evidence: `dev/curve_ends_guides/FINDINGS_posterior_plan_steps0to2_2026-12-06.md`
  in the I-SPI refactor repository.

# curveRbayes 0.7.0

* **LOO tie rule (parsimony).** Model selection no longer lets Monte Carlo
  noise choose between near-equal models. An eligible model within
  `loo_tie_threshold` elpd (new argument, default 4) of the best eligible
  model, or within 2 standard errors of the paired elpd difference, is tied
  with it, and the tied model with the fewest parameters is chosen (then the
  better elpd). Uses `curveRcore::select_best_eligible()`'s tie rule, so the
  requirement is now curveRcore >= 0.10.0. The criterion label becomes
  `LOO+eligibility+parsimony`; `selection$best_by_score`, `$tied_models` and
  `$tie_table` record what the rule did. `loo_tie_threshold = NULL` restores
  the top-elpd choice.
* Why: on a simulated two-plate bead group the four eligible models' elpd
  were within 0.7 of each other (far inside their standard errors), and the
  winner flipped between logistic5 and loglogistic5 when only the units of
  the concentration axis changed, moving back-calculated concentrations by up
  to 0.45 log10 near the ends of the curve. Each model's own posterior moved
  with the axis exactly as it should; only the choice was unstable.

# curveRbayes 0.6.1

* Requires curveRcore >= 0.9.0, which adds hook (prozone) detection and
  masking (`preprocess_standards(hook_handling = "mask")`). Masking happens
  upstream of the fit, so the engine receives the masked standards and needs no
  logic change. Existing calls (`hook_handling` unset) behave as before.

# curveRbayes 0.6.0

Origin: ELISA project 118 (absorbance, wells <= 0 after wavelength
correction). Bayesian fits on the log response failed on every plate while
the frequentist fits passed; on the raw response both worked but the LLOQ
rose ("losing the low responses").

* **Blanks are no longer in the likelihood.** The Stan models fitted blank
  wells as `blank ~ student_t(nu, a[p], sigma_blank)`, a leftover from an
  experimental phase. Two disagreeing blanks per plate made the lower
  asymptote multimodal on the log scale. Blanks are now stored for QA and
  plotting only, as in curveRfreq; `build_stan_data()` loses its `blanks`
  argument.
* **Additive + proportional noise model.** `fit_calibration_bayes()` and
  `build_stan_data()` gain `noise_model`: `"constant"` (default, one
  `sigma_obs`, as before) or `"add_prop"`, with
  `sigma_raw^2 = sigma_add^2 + (cv * mu)^2` on the raw mean, converted to a
  log10 response by the delta method. `sigma_add` and `cv` are pooled across
  the plates of the fit, with priors half-normal(0, 10% of the raw response
  range) and half-normal(0, 0.2). The precision profile and the samples
  draw measurement noise from the same model (`curveRcore::noise_sd()`);
  `noise_mode` reads `"measurement_add_prop"`. Use it for absorbance, where
  constant noise on the raw scale raises the LLOQ and constant noise on the
  log scale lowers the ULOQ.
* **The power-of-mean noise term is removed.** `exp(log_sigma0 + slope *
  log|mu|)` was undefined on a log10 response (mu crosses 0 at response 1,
  so sigma went to 0). It was off by default and no stored fit used it.
  `use_heteroscedastic_noise` is deprecated: `TRUE` maps to
  `noise_model = "add_prop"` with a warning.
* **Samples share the standards' response axis.** `fit_calibration_bayes()`
  and `predict_samples_bayes()` gain `response_adjustment` (from
  `curveRcore::compute_response_adjustment()`, returned by
  `preprocess_standards()`), so samples get the same blank value and offset
  for values <= 0 as the standards, instead of a separate floor at 1e-6.
  `meta$response_offset` records the offset. NULL keeps the old transform.
* The population summary leaves out noise terms the likelihood did not use
  (`sigma_add`, `cv` under constant noise; `sigma_obs` under `add_prop`);
  the draws keep them. `summary_table_bayes()`'s `noise_mode` column now holds
  the noise model name.
* Requires curveRcore 0.8.0.

# curveRbayes 0.5.2

* **Reproducible measurement noise.** With `include_measurement_error = TRUE`
  (the default) the noise added before back-calculation, and the thinning of
  posterior draws (`n_draws`), were drawn from R's global random-number
  generator without a seed, so two runs of the same job with the same `seed`
  gave different sample estimates (up to 2% inside the dynamic range, up to
  25% above ULOQ). They now come from one stream per curve, seeded from the
  fit's `seed` and the curve's index (`predict_grid_bayes()` and
  `predict_samples_bayes()` gain `seed`, passed by `fit_calibration_bayes()`):
  * the same seed gives identical grids and sample estimates, and the caller's
    random-number state is left untouched;
  * a sample's estimate no longer depends on which other samples are
    back-calculated with it, or on their order;
  * the grid and the samples use the same noise draws.
  Each sample's distribution is unchanged; results differ from 0.5.1 by Monte
  Carlo noise only. Without a seed the stream is drawn from the global RNG as
  before.
* **Reference tests split.** `test-reference-bayes.R` compares with the June
  2026 snapshot, which predates measurement noise in the back-calculation, so
  it now fits with `include_measurement_error = FALSE` (the condition the
  snapshot was made under); it checks that fits and the curve-only
  back-calculation are unchanged. (The June grid already added measurement
  noise; only the June samples did not. So the June grid is compared with a
  noise-on fit, in the new file.) The default (noise on, seeded) is checked by
  the new `test-reference-bayes-me.R` against its own snapshot
  (`data-raw/generate_reference_bayes_me.R`), with tolerances by region of the
  curve. Both files fit once and reuse the result.

# curveRbayes 0.5.1

* Maintenance release: no functional changes. Rebuilt and documented against
  curveRcore 0.5.2 (whose `getting-started` vignette now covers censoring and
  precision weights).

# curveRbayes 0.5.0

* **Predictive intervals and threshold probabilities for test samples.**
  `predict_samples_bayes()` now also inverts every posterior draw with
  out-of-range responses kept as censored (`curveRcore::invert_with_bounds()`)
  and adds `conc_q_lo` / `conc_q_med` / `conc_q_hi`, `p_below_lloq`,
  `p_above_uloq`, `p_below_cutoff`, `frac_draws_below_a` and
  `frac_draws_above_d` via `curveRcore::summarize_conc_draws()`. New
  `decision_cutoff` argument on `fit_calibration_bayes()` (recorded in
  `$meta`).
* `se_concentration` / `pcov` / `final_concentration` are byte-identical to
  0.4.3 for the same posterior and seed: the new path reuses each draw's
  already-sampled response and adds no RNG calls. The new `frac_draws_*`
  columns show how many draws those legacy summaries drop.
* Requires `curveRcore (>= 0.5.0)`.
* Vignette: replaced the stale "noise is NOT injected for test samples"
  section — samples follow `include_measurement_error` (default `TRUE`), the
  same setting as the grid.
* **Bug fix:** `fit_calibration_bayes()` now passes `is_log_response` to
  `predict_samples_bayes()` (the argument had been commented out), so test
  samples are back-calculated on the same response scale as the standards.
  Previously samples always assumed a log10 response; results change only for
  fits with `is_log_response = FALSE` (set through the settings cascade).
* Known, pre-existing: `test-reference-bayes.R` "sample predictions match
  reference" fails on the stored fixture with the 0.4.3 code as well;
  regenerate the fixture.

# curveRbayes 0.4.3 (2026-09-26)

* Declared the real dependency floor: `Imports: curveRcore (>= 0.4.0)`.
  `fit_calibration_bayes()` passes `population =` to
  `new_calibration_result_multiplate()`, which curveRcore only accepts from
  0.4.0. With no floor, a clean install could resolve curveRcore 0.2.0 and then
  fail every fit with `unused argument (population = population)` at the end of
  the run.
* `hierarchical_loglogistic4.stan` now uses `sigma_log_c ~ cauchy(0, 0.5)`,
  completing the half-Cauchy switch from 0.4.2+. That family estimates the
  location on the log scale and so names its between-plate SD `sigma_log_c`; the
  original patch matched `sigma_(a|d|c|log_b)` and skipped it, leaving one
  family with a half-Normal location tau while the other four were half-Cauchy.
  The scale is 0.5, not the previous 1.0, because a half-Cauchy(0, 1) on a
  log-EC50 SD admits implausibly large between-plate spread.
* Version bump so the tag uniquely identifies the code. `main` had carried the
  LOO-stacking fix, the Gompertz overflow guard, the `reduce_sum` threading and
  the half-Cauchy taus while still declaring 0.4.2, so two materially different
  package states both answered `packageVersion("curveRbayes")` with "0.4.2".


# curveRbayes 0.4.2

* Created a new pcov_gate_class and changed the basis for pcov_pass classifcations.


# curveRbayes 0.4.1

* fit_calibration_bayes() now passes pcov_threshold explicitly into predict_samples_bayes() instead of relying on that function's own default, so per-sample pcov_pass always reflects the study's configured threshold.



# [unreleased] curveRbayes (2026-08-22)

* **Fixed**
- `build_stan_data()`: NA blank responses (not just NA curve_id indices) are
  now dropped before constructing the Stan data list. Previously a single NA
  MFI in a blank well aborted the entire multiplate fit with
  "Variable 'blank_response' has NA values", independent of `blank_option`.
  Groups with all-NA blanks now fit from standards alone (N_blanks = 0).
  Discovered: cloneB_GaPs ipv1/IgG2. (stan_data.R:56)
  
# curveRbayes 0.4.0 (2026-07-29)

* **Unified the precision-profile variance definition** across the grid and the
  per-sample back-calculation via a new `include_measurement_error` argument to
  `fit_calibration_bayes()` (default `TRUE`), threaded identically into
  `predict_grid_bayes()` and `predict_samples_bayes()`. This closes the gap where
  Bayesian sample points floated ~9.6 %CV below the precision profile with a
  concentration-dependent slope: with the default they now lie on the
  measurement/CDAN profile.
* `predict_grid_bayes()` and `predict_samples_bayes()` now share a single
  `.obs_noise_sigma()` noise definition, so the grid and sample paths cannot
  diverge again.
* `include_measurement_error = FALSE` yields a curve/parameter-uncertainty-only
  profile; in that mode the grid inverts a fixed posterior-mean reference response
  across draws (non-degenerate) to match the sample path.
* The active mode is recorded in the `noise_mode` column and in the result `meta`.

# curveRbayes 0.2.0

* Initial release.
* `fit_calibration_bayes()` — hierarchical Bayesian calibration across one
  or more `curve_id` values simultaneously via Stan. Returns a
  `calibration_result_multiplate` matching the curveRfreq output contract.
* Five Stan model families: `logistic4`, `logistic5`, `loglogistic4`,
  `loglogistic5`, `gompertz4` — all with non-centred parameterisation (NCP)
  and `reduce_sum` map-reduce likelihood for multi-core speedup.
* `compile_stan_model()` — compiles (and caches) a Stan model via cmdstanr.
* `fit_bayes_single()` — runs HMC/NUTS sampling for one model family across
  all curve_ids and returns posterior draws plus NUTS diagnostics
  (divergences, max treedepth, E-BFMI).
* `extract_curve_params()` — extracts per-curve posterior summaries
  (mean, SD, 2.5/50/97.5 quantiles) from a fitted model object.
* `build_stan_data()` — converts preprocessed stacked standards into the
  named-list format expected by the Stan `data {}` block, including all
  data-adaptive prior scalars.
* `compute_dynamic_priors()` — constructs weakly informative, data-adaptive
  hyperpriors from the preprocessed standards. Supports `fixed_a` soft
  constraint for poorly-identified lower asymptotes.
* `predict_grid_bayes()` — CDAN (Concentration-Dependent Assay Noise)
  precision grid: three-step procedure of posterior draw → forward
  evaluation → Student-t noise injection → analytical back-calculation,
  producing `pcov` and `pcov_rmse` precision profiles at every grid point.
* `predict_samples_bayes()` — back-calculates test-sample concentrations
  from posterior draws without noise injection (observed response is already
  the noisy measurement). Returns `final_concentration`, `se_concentration`,
  `pcov`, and `pcov_pass` per sample.
* `compute_loo()` / `compare_models_loo()` — PSIS-LOO cross-validation and
  Bayesian stacking weights via the `loo` package.
* `summary_table_bayes()` / `collect_samples_bayes()` — tidy extraction from
  `calibration_result_multiplate` objects (multiplate and legacy single-curve
  formats both supported).
* Two eligibility gates active on the Bayesian path: `rel_se` (posterior
  SD / |mean| per parameter) and `dynamic_range` (log10 upper/lower
  asymptote ratio). `at_bound` and `vcov_condition` gates are bypassed
  (no hard constraints; no vcov matrix).
* Global eligibility: a model must pass both gates on **all** curve_ids
  to be eligible for back-calculation.
* `bead_assay_example` synthetic dataset: two antigens × three plates,
  six `curve_id` values.

# curveRbayes <next>

## Verified compatible with curveRcore 0.3.0 (mask-aware preprocessing)

* No code changes required. `fit_calibration_bayes()` receives already-
  preprocessed standards/blanks and only the *included* subset (worker-filtered).
  Verified no internal re-preprocessing and no DB reads: `stan_data()` builds the
  blank baseline term directly from the passed `blanks` (mapped by `curve_id`),
  which are the included blanks, so the baseline/lower-asymptote term and the fit
  are identical to pre-0.3.0 behaviour. Masked points are never seen by the model.
