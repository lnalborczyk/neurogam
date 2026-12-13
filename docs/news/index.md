# Changelog

## neurogam 0.1.1

CRAN release: 2026-12-12

### New features

- Implementing more sensible default values for `baseline_window()` in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)
  (1D analyses).
- Supporting `stanli` backend in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md).

### Bug fixes

- Fixing the ordering of contrasts levels.
  ([\#13](https://github.com/lnalborczyk/neurogam/issues/13))
- Ensure cluster detection at the participant level use the
  participant-specific baseline-derived ROPE (cf. `utils.R`).

### Other changes

- Fixing a code error and using more efficient Duchon splines in the
  spatio-temporal vignette, thanks to Jiahui Fan.

## neurogam 0.1.0

- Preparing for initial CRAN submission (updating and reorganising the
  vignettes, cleaning the documentation, etc).

## neurogam 0.0.5

### New features

- Implementing spatio-temporal BGAMMs for modelling EEG data in both
  space and time.
  ([\#8](https://github.com/lnalborczyk/neurogam/issues/8))
- Unified API for processing results.
- Re-structuring the
  [`find_clusters()`](https://lnalborczyk.github.io/neurogam/reference/find_clusters.md)
  approach (now work with any number of dimensions and accepts input
  adjacency matrices).
- Adding a `baseline_window` argument to
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)
  used to compute the ROPE (i.e., maximum absolute value of the
  `credible_interval`% credible interval during this baseline period).
- This baseline approach leads to the new ROPE default (i.e.,
  `odds_mode = "directional_rope"`) for 1D temporal data.

### Other changes

- Allowing to pass more arguments to
  [`brm()`](https://paulbuerkner.com/brms/reference/brm.html) in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)
  via the `...` argument, thanks to Maël Delem.
  ([\#10](https://github.com/lnalborczyk/neurogam/issues/10))
- When including varying smooths in
  [`make_bgam_formula()`](https://lnalborczyk.github.io/neurogam/reference/make_bgam_formula.md),
  the default is now to exclude varying intercept and slope.
- When including varying smooths in
  [`make_bgam_formula()`](https://lnalborczyk.github.io/neurogam/reference/make_bgam_formula.md),
  the default is now to use a k-value of `floor(kvalue/2)` for the
  varying (by-participant) smooths.

### Bug fixes

- Fixing the `stan_model_args` issue when using the `rstan` backend,
  thanks to Maël Delem.
  ([\#10](https://github.com/lnalborczyk/neurogam/issues/10))
- Fixing the [`se()`](https://rdrr.io/pkg/plotfunctions/man/se.html)
  value (should be SEM instead of SD).

## neurogam 0.0.4

### New features

- Implementing 2D temporal BGAMs, which can be useful for modelling
  cross-temporal decoding generalisation matrices. Such models can be
  fitted by defining two time columns (i.e., training and testing times)
  in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md).
  For instance,
  `testing_through_time(..., time_id = c(train_time, test_time), ...)`.
- Implementing post-processing methods (e.g.,
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)) for 2D
  temporal models.
- Adding a `previous_model` argument to
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md).
  This allows to pass an existing `neurogam` model (previously fitted
  with
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)),
  which may be useful for exploring the effects of the `threshold`
  parameters (this avoids re-fitting the model).

### Other changes

- Including the `timegen_data` (2D temporal data).
- Including a new vignette on 2D temporal models using the
  `timegen_data` data.
- Including a new vignette on checking and modelling residual
  auto-correlation (for 1D temporal data).
- Allowing to use within-chain parallelisation in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)
  via the `threads` argument.
- Allowing to save the fitted `brms` model in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)
  via the `save` argument.
- Re-factoring the
  [`check_residual_autocorrelation()`](https://lnalborczyk.github.io/neurogam/reference/check_residual_autocorrelation.md)
  function to use `residuals.brmsfit()` and returns credible intervals.

### Bug fixes

- Fixing the specification of AR terms in
  [`make_bgam_formula()`](https://lnalborczyk.github.io/neurogam/reference/make_bgam_formula.md)
  (now works for both participant- and group-level models).
- The
  [`check_residual_autocorrelation()`](https://lnalborczyk.github.io/neurogam/reference/check_residual_autocorrelation.md)
  function now works when `multilevel = "group"`.

## neurogam 0.0.3

### New features

- Implementing the
  [`recommend_k()`](https://lnalborczyk.github.io/neurogam/reference/recommend_k.md)
  function, running model comparison with varying basis dimension (k).
- Implementing a
  [`ppc()`](https://lnalborczyk.github.io/neurogam/reference/ppc.md)
  method for `cluster_results` objects.
  ([\#2](https://github.com/lnalborczyk/neurogam/issues/2))
- Adding support for modelling auto-correlation via
  `testing_through_time(include_ar_term == TRUE)`.
- Implementing the
  [`check_residual_autocorrelation()`](https://lnalborczyk.github.io/neurogam/reference/check_residual_autocorrelation.md)
  function to visualise auto-correlation of the residuals.
- New
  [`plot_sensors()`](https://lnalborczyk.github.io/neurogam/reference/plot_sensors.md)
  and
  [`plot_eeg()`](https://lnalborczyk.github.io/neurogam/reference/plot_eeg.md)
  functions to visualise EEG sensors grid, EEG raw data, and GAM
  predictions.
- Adding support for returning participant-level onsets in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md),
  [`find_clusters()`](https://lnalborczyk.github.io/neurogam/reference/find_clusters.md),
  and related methods such as
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
  ([\#4](https://github.com/lnalborczyk/neurogam/issues/4))
- Adding support for [`binomial()`](https://rdrr.io/r/stats/family.html)
  responses. ([\#7](https://github.com/lnalborczyk/neurogam/issues/7))
- Adding support for continuous predictors in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md).
  ([\#1](https://github.com/lnalborczyk/neurogam/issues/1))
- Allowing to pass a precomputed outcome SD to
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md).
- Adding the `use_se` argument in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)
  and
  [`make_bgam_formula()`](https://lnalborczyk.github.io/neurogam/reference/make_bgam_formula.md).

### Other changes

- Improved documentation for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods.
- Removed the `multilevel = "full"` option (too slow).
- Now returns clusters with both positive and negative signs in
  [`find_clusters()`](https://lnalborczyk.github.io/neurogam/reference/find_clusters.md).
- Allowing to manually specify fill limits in
  [`plot_eeg()`](https://lnalborczyk.github.io/neurogam/reference/plot_eeg.md).
- Allowing `ggplot2` theme to be modified in plotting functions.
- Providing a more informative error message after internal data summary
  when `outcome_sd` contains NAs.

### Bug fixes

- Fixing aberrant PPCs in the
  [`ppc()`](https://lnalborczyk.github.io/neurogam/reference/ppc.md)
  method (and simplifying arguments with
  `ppc_type = c("group", "participant")`).
- Allowing “negative” clusters in `cluster_results`
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.
- Fixing error in
  [`testing_through_time()`](https://lnalborczyk.github.io/neurogam/reference/testing_through_time.md)
  when `multilevel = "summary"` and `include_ar_term == TRUE`.
- Fixing the `varying_smooth_term` error in
  [`make_bgam_formula()`](https://lnalborczyk.github.io/neurogam/reference/make_bgam_formula.md)
  when `predictor_id = NA`.

## neurogam 0.0.2

### New features

- Allowing 3 different models to be fitted: full GAMM, GAMM with summary
  statistics (recommended), or group-level GAM.
- Adding further support for presence or absence of predictor (e.g.,
  group, condition). When `predictor_id = NA`, `neurogam` now tests
  signal against 0 through time.
- Implementing [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods for
  `cluster_results` objects.
- Improved plotting: now plotting the GAM predictions with raw data and
  improved clusters aesthetics.

### Other changes

- Improved functions documentation and new package website.
- Factoring posterior odds computation within internal functions.

### Bug fixes

- Fixing group-level posterior predictions when multilevel is “full” or
  “summary”.

## neurogam 0.0.1

- Pushing the first version of `neurogam`.
