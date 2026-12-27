<h5>
Development Level: <span style="color:orange">Beta</span>
</h5>

# intFRT

**intFRT** estimates treatment effects in randomized trials that use
external controls (ECs). Conformal selective borrowing (CSB) uses trial
controls to decide which ECs to include. A Fisher randomization test
(FRT) repeats that decision for each reassignment of treatment.

Use `ec_borrow()` to estimate a mean difference for continuous outcomes
or a risk difference for binary outcomes. For adaptive CSB, set
`adaptive = TRUE` with `method = "CfAIPW"` or `method = "CfACW"`.
The same function also supports IPW, CW, OM, AIPW and ACW.
With an intercept-only sampling model (`ss = ~ 1`), CW, ACW and CfACW
assign equal calibration weights to the borrowed controls.

## Installation

Install the latest version from GitHub. The examples below require
intFRT 0.3.0.9003 or later.

```r
# install.packages("pak")
pak::pkg_install("IntegrativeStats/intFRT")

# To reproduce a specific revision, replace SHA with its commit ID.
# pak::pkg_install("IntegrativeStats/intFRT@SHA")

# From the root of a local checkout, use the following command.
# pak::local_install(".", upgrade = FALSE)
```

## Adaptive borrowing and Fisher randomization tests

When the data determine the selection threshold, use `adaptive = TRUE`
to repeat threshold selection in every randomization. In a completely
randomized trial, `ec_borrow()` preserves the arm sizes, recalculates
conformal scores, selects ECs and refits the models for each reassignment.
The outcomes and external data stay fixed. The default `adaptive = FALSE`
keeps `gamma.select` fixed for analyses with a prespecified threshold.

With `method = "CfAIPW"`, the FRT reports separate tests for no borrowing
(NB), full borrowing (FB) with AIPW and adaptive CSB. To use ACW for FB
and its selective version for CSB, change `method` to `"CfACW"`.

Both examples use `seed` for the conformal folds and `fisher.seed` for
the treatment assignments. The ten draws keep the examples quick.
For an analysis, use more draws and check the Monte Carlo standard errors.

The toy trial has 100 participants and 50 external controls. Each data
frame contains an outcome `Y`, a treatment indicator `A` and two baseline
covariates, `X1` and `X2`. Pass both data frames to `dataInput()` with
the trial first. Only the EC treatment column may be omitted, in which
case `dataInput()` sets it to zero. A missing outcome or model covariate
column triggers an error.

```r
library(intFRT)
data("intFRTToy", package = "intFRT")
```

### Continuous outcome

We estimate the mean treatment effect in the trial population. Adaptive
CSB uses CV+ with absolute residuals (`"AR"`) by default. Other continuous
scores are `"localAR"` and `"CQR"`. For example, set
`cf.control = list(score = "CQR")` with an `"rq"` or `"grf"` regressor.
The fit estimates the residual variance ratio using the randomized
controls and selected ECs.

```r
continuous <- dataInput(
  RCT = intFRTToy.rct, EC = intFRTToy.ec,
  models = list(outcome = Y ~ A + X1 + X2, ps = A ~ 1,
                ss = ~ X2, cf = ~ X1 + X2)
)
fit_cont <- ec_borrow(
  continuous[[1L]], continuous[[2L]], outcome.type = "cont",
  method = "CfAIPW", adaptive = TRUE,
  gamma.grid = (0:10) / 10, n.fisher = 10L,
  seed = 1234, fisher.seed = 2026
)
fit_cont$gamma.select
fit_cont$grid
fit_cont$frt
fit_cont$fallback$ec.residual.df$count

# Read the selected threshold for each randomization.
fit_cont$grid$gamma[fit_cont$permutations[, "index"]]
```

The observed fit selects a threshold of 0.8 and borrows 6 of the 50 ECs.
The final line shows the thresholds selected under reassignment. For
example, the first three draws select 0.7, 0.8 and 0.5.

If the selected ECs leave no residual degrees of freedom to estimate
their variance, that candidate uses NB. In `fit_cont$fallback$ec.residual.df`,
`observed` flags affected thresholds for the observed assignment and
`permutations` records the flags by randomization and threshold. `count`
gives the number of randomizations with at least one affected candidate.
If the separate FB estimate cannot be computed using all ECs, the
function stops with an error.

```r
set.seed(731)
plot(fit_cont, data.rct = continuous[[1L]], data.ec = continuous[[2L]])
```

![External controls selected for the mean difference](man/figures/README-unnamed-chunk-11-1.png)

### Binary outcome

For illustration, define the event as `Y > 1` in both data sources.
The test statistic is the risk difference. Adaptive CSB uses CV+ with
nearest-neighbor scores (`"NN"`) calibrated separately within each outcome
label (`label.conditional = TRUE`).

```r
# Use the same illustrative endpoint in both data sources.
intFRTToy.rct$binaryY <- as.integer(intFRTToy.rct$Y > 1)
intFRTToy.ec$binaryY <- as.integer(intFRTToy.ec$Y > 1)
binary <- dataInput(
  RCT = intFRTToy.rct, EC = intFRTToy.ec,
  models = list(outcome = binaryY ~ A + X1 + X2, ps = A ~ 1,
                ss = ~ X2, cf = ~ X1 + X2)
)
fit_bin <- ec_borrow(
  binary[[1L]], binary[[2L]], outcome.type = "bin",
  method = "CfAIPW", adaptive = TRUE,
  gamma.grid = (0:10) / 10, n.fisher = 10L,
  seed = 1234, fisher.seed = 2026
)
fit_bin$gamma.select
fit_bin$grid
fit_bin$frt
fit_bin$fallback$count
fit_bin$grid$gamma[fit_bin$permutations[, "index"]]
```

The observed fit selects a threshold of 0.6 and borrows 8 ECs.
`fit_bin$fallback$count` counts reassignments in which either outcome
label had fewer than three randomized controls, the default minimum for
calibration. In these draws CSB skips tuning, records a threshold of 1
and uses no borrowing. Full borrowing still uses all ECs.

```r
set.seed(731)
plot(fit_bin, data.rct = binary[[1L]], data.ec = binary[[2L]])
```

![External controls selected for the risk difference](man/figures/README-unnamed-chunk-17-1.png)

### Reading the results

- `grid` shows each candidate fit for the observed assignment. The estimate
  is in `ate` for continuous outcomes and `rd` for binary outcomes.
  When calibration succeeds, the smallest threshold minimizing
  `corrected` is selected.
- `id.sel` indexes the selected EC rows after `dataInput()` removes
  incomplete observations.
  A conformal p-value must be strictly greater than the threshold.
  If fewer than five ECs qualify, that candidate uses no borrowing.
- `frt` reports two-sided tests for no borrowing (NB), full borrowing
  (FB) and conformal selective borrowing (CSB). The `p` column gives
  the randomization p-value and `mcse` its Monte Carlo standard error.
- `permutations` records the three effect estimates and the index of the
  selected threshold for each draw.

See `?ec_borrow` for scoring options and the paired variance
correction, and [NEWS](NEWS.md) for changes to selection at ties.
