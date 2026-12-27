# intFRT 0.3.0.9004

## Changes to CSB defaults

* Both `CfAIPW` and `CfACW` now use the same ten-fold CV+ defaults with
  prespecified and tuned thresholds. For continuous outcomes, CQR
  replaces absolute residuals. The default quantile forest fits the
  0.025 and 0.975 quantiles. For binary outcomes, the default is now
  label-conditional NN with one neighbor, as in the previous tuned fit.
  `Regressor("NN")` also defaults to one neighbor when `k` is omitted.
  The default for `adaptive` remains `FALSE`.
* **Earlier calls can select different ECs.** Use `cf.control = list(score = "AR")`
  for the previous continuous score or the previous binary score with a
  prespecified threshold. To retain pooled binary ranks for NN or NNR,
  specify `label.conditional = FALSE` in `cf.control`. For a previous
  two-neighbor fit, set `cf.regressor = Regressor("NN", list(k = 2L))`.
  The legacy `compute_ada_gamma()` bootstrap is unchanged. It passes
  scoring options to `ec_borrow()`, so specify the old score when replaying
  an earlier analysis.

## Corrections

* With a label-conditional split, NN and NNR now count only calibration
  controls with the EC's outcome in both the numerator and denominator.
  Previously the split was stratified but both labels entered the rank.
  Each label retains at least one calibration control. The training
  fraction must be strictly between zero and one.
* Label-conditional CV+ with NNR now uses both outcome classes in training
  to calculate the distance ratio. Only same-label controls contribute to
  the rank. Label-conditional CV+ with NN retains its original folds.
* For `type = "full"`, binary NN (default) and NNR now exclude each
  subject from its own neighbors in the augmented sample. Other
  subjects at distance zero still count. Previously, self-matches
  could give every EC a p-value of 1 when `k = 1`. Ranks still pool
  the two labels. The augmented data use the trial factor encoding.
* Quantile forests now use the training fold's factor levels, contrasts
  and column order for prediction. Reordering factor levels in external
  data no longer changes CQR scores. Unseen levels produce an error.
* Corrected the descriptions of CV+, full conformal prediction, default
  scoring models and binary calibration skips. The continuous tutorial
  example now runs CQR and displays the results from that fit.

# intFRT 0.3.0.9003

* Use `ec_borrow(..., method = "CfAIPW", adaptive = TRUE)` or
  `method = "CfACW"` to select the CSB threshold for continuous or binary
  outcomes. This replaces the development function `ec_borrow_adaptive()`.
  Specify `outcome.type = "bin"` for binary outcomes because `ec_borrow()`
  defaults to continuous outcomes. Existing calls default to
  `adaptive = FALSE`. The arguments added after `...` must be named.
* Both methods repeat CV+ scoring, selection, fitting and threshold
  tuning in each randomization. The full borrowing comparison uses
  AIPW for CfAIPW and ACW for CfACW. Use `gamma.grid` to tune the
  threshold and `gamma.select` to prespecify it. Threshold selection
  uses analytic variances and runs on one core.
* With `ss = ~ 1`, CW, ACW and CfACW now use uniform
  calibration weights because there are no covariates to balance.
  Each external control has weight 1 divided by the number borrowed
  before scaling to the trial size. Previously this fit could fail.
* Corrected the return values of CW, IPW, sIPW, OM and binary NbUnadj
  when no bootstrap is requested. They report point estimates and mark unavailable standard
  errors, Wald intervals and Wald p-values as `NA`. Previously binary
  estimates could fail during interval construction.
* Fixed undercounting of numerical ties in FRTs with or without threshold tuning.
  Comparisons allow 64 machine epsilons times the largest absolute
  statistic or reference scale (one for binary outcomes, trial outcome
  SD for continuous outcomes). The strict CSB screen remains `p > gamma`.
  In a 99-draw binary regression test, 12 ties and one larger statistic
  give a plus-one p-value of 0.14 for NB, FB and CSB. Earlier values
  were 0.02, 0.03 and 0.03.
* Nearest-neighbor predictions now use the training factor levels,
  contrasts and column order. Reordering external factor levels cannot
  change the distances. Unseen levels produce an error.
* For continuous CSB, a candidate whose external outcome model (lm or
  glm) has no residual degrees of freedom uses no borrowing in both
  observed and randomized fits. `fallback$ec.residual.df` records the
  affected thresholds and counts reassignments with any such fallback.
  A separate full-borrowing fit still uses all external controls. An
  inestimable variance ratio stops the analysis, even with a finite cap.
* Joint `dataInput()` calls now reject missing external outcome or
  required covariate columns. Only the treatment column can be omitted
  and filled with zeros. Existing row-wise missing-data handling is unchanged.
* The continuous diagnostic plot now uses the fitted sampling probability
  on the horizontal axis. This corrects the plotted values without
  changing the weights used for estimation.

# intFRT 0.3.0.9002

* `ec_borrow_adaptive()` now handles continuous outcomes with CfAIPW.
  Both continuous and binary tests re-estimate the selection threshold
  for every treatment reassignment. The README and tutorial demonstrate
  both workflows. The previous examples remain available in Git history.

* Fixed a boundary error in CSB. For binary and continuous outcomes, both
  CfAIPW and CfACW now require a conformal p-value strictly above the
  selection threshold. This also applies in resampling and randomization
  tests. A threshold of 1 always gives no borrowing. Earlier fixed-threshold
  results can change at ties.
* Cross-validation now pools comparison counts before dividing. Ties in
  calibration scores and in the randomization test still count.
