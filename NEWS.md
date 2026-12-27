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
