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
