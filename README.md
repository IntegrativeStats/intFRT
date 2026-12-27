<h5>
Development Level: <span style="color:orange">Beta</span>
</h5>

# intFRT

**intFRT** estimates treatment effects in randomized trials that use
external controls (ECs). Conformal selective borrowing (CSB) uses trial
controls to decide which ECs to include. A Fisher randomization test
(FRT) repeats that decision for each reassignment of treatment.

Use `ec_borrow_adaptive()` for adaptive CSB with CfAIPW. It estimates a
mean difference for continuous outcomes and a risk difference for binary
outcomes. The same call returns the no-borrowing and full-borrowing
comparisons when you request an FRT. For other estimators, including
IPW, CW, OM, AIPW and ACW, see `?ec_borrow`.

## Installation

The examples below require intFRT 0.3.0.9002 or later. To install this
version from a local checkout, run the following in the package root.

```r
# install.packages("pak")
pak::local_install(".", upgrade = FALSE)
```

To install a published revision from [GitHub](https://github.com/IntegrativeStats/intFRT),
use `pak::pkg_install("IntegrativeStats/intFRT@SHA")`, replacing `SHA`
with the commit containing the version of this README you are following.

## Adaptive borrowing and Fisher randomization tests

For a completely randomized trial, use `ec_borrow_adaptive()` to test
the sharp null of no treatment effect for any trial participant. For
each reassignment, the function preserves the trial arm sizes, recalculates
conformal scores, selects external controls (ECs), refits the models and
chooses the threshold again. The outcomes and external data stay fixed.

Both examples use `seed` for the conformal folds and `fisher.seed` for
the treatment assignments. The ten draws keep the examples quick.
For an analysis, use more draws and check the Monte Carlo standard errors.

The toy trial has 100 participants and 50 external controls. Each data
frame contains an outcome `Y`, a treatment indicator `A` and two baseline
covariates, `X1` and `X2`.

```r
library(intFRT)
data("intFRTToy", package = "intFRT")
```

### Continuous outcome

We estimate the mean treatment effect in the trial population. The default score
is the absolute residual. For each candidate set, the fit estimates the
residual variance ratio using the randomized controls and selected ECs.

```r
continuous <- dataInput(
  RCT = intFRTToy.rct, EC = intFRTToy.ec,
  models = list(outcome = Y ~ A + X1 + X2, ps = A ~ 1,
                ss = ~ X2, cf = ~ X1 + X2)
)
fit_cont <- ec_borrow_adaptive(
  continuous[[1L]], continuous[[2L]], outcome.type = "cont",
  gamma.grid = (0:10) / 10, n.fisher = 10L,
  seed = 1234, fisher.seed = 2026
)
fit_cont$gamma.select
fit_cont$grid
fit_cont$frt

# Read the selected threshold for each randomization.
fit_cont$grid$gamma[fit_cont$permutations[, "index"]]
```

The observed fit selects a threshold of 0.8 and borrows 6 of the 50 ECs.
The final line shows the thresholds selected under reassignment. For
example, the first three draws select 0.7, 0.8 and 0.5.

```r
set.seed(731)
plot(fit_cont, data.rct = continuous[[1L]], data.ec = continuous[[2L]])
```

![External controls selected for the mean difference](man/figures/README-unnamed-chunk-11-1.png)

### Binary outcome

For illustration, define the event as `Y > 1` in both data sources.
The test statistic is the risk difference. By default, the function
calibrates nearest-neighbor scores separately within each outcome label.

```r
# Use the same illustrative endpoint in both data sources.
intFRTToy.rct$binaryY <- as.integer(intFRTToy.rct$Y > 1)
intFRTToy.ec$binaryY <- as.integer(intFRTToy.ec$Y > 1)
binary <- dataInput(
  RCT = intFRTToy.rct, EC = intFRTToy.ec,
  models = list(outcome = binaryY ~ A + X1 + X2, ps = A ~ 1,
                ss = ~ X2, cf = ~ X1 + X2)
)
fit_bin <- ec_borrow_adaptive(
  binary[[1L]], binary[[2L]], outcome.type = "bin",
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
- `id.sel` gives the row indices of the selected ECs in the input data.
  A conformal p-value must be strictly greater than the threshold.
  If fewer than five ECs qualify, that candidate uses no borrowing.
- `frt` reports two-sided tests for no borrowing (NB), full borrowing
  (FB) and conformal selective borrowing (CSB). The `p` column gives
  the randomization p-value and `mcse` its Monte Carlo standard error.
- `permutations` records the three effect estimates and the index of the
  selected threshold for each draw.

See `?ec_borrow_adaptive` for scoring options and the paired variance
correction, and [NEWS](NEWS.md) for changes to selection at ties.
