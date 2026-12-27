<h5>
Development Level: <span style="color:orange">Beta</span>
</h5>

# intFRT

The goal of **intFRT** is to **int**egrate randomized controlled trials
(RCTs) with external controls (ECs) in hybrid controlled trials using
Fisher randomization tests (**FRT**) and Conformal Selective Borrowing
(CSB). The package helps researchers estimate the average treatment
effect (ATE) in the trial population and test the sharp null of no
treatment effect.

🎲 **Fisher Randomization Tests (FRT)**

Under complete randomization, the FRT reassigns treatment within the
trial while preserving arm sizes. Repeating the full analysis for each
assignment controls the Type I error rate under the sharp null.

🧲 **Conformal Selective Borrowing (CSB)**

CSB uses conformal scores to select ECs whose outcomes appear compatible
with those of randomized controls given their covariates. The resulting
ATE estimate can also serve as the FRT statistic. Selective borrowing
aims to improve precision and power while limiting bias from borrowing
incompatible controls.

⚙️ **Adaptive Selection Threshold**

Set `adaptive = TRUE` in `ec_borrow()` to select the CSB threshold
by minimizing the estimated mean squared error of the ATE estimator.
The FRT repeats threshold selection for every treatment reassignment.

📊 **Flexible Estimator Options**

Compare CSB (`CfAIPW` or `CfACW`) with no borrowing or full borrowing.
Options include IPW, stabilized IPW (`sIPW`), CW, OM, AIPW and ACW.
For continuous outcomes, estimate a mean difference. For binary
outcomes, estimate a risk difference. These estimators can also serve
as FRT statistics. To obtain Wald intervals with OM, IPW, sIPW or CW,
request bootstrap standard errors with `n.boot`.

## Installation

Install the latest version from GitHub. The examples below require
intFRT 0.3.0.9003 or later.

```r
# install.packages("pak")
pak::pkg_install("IntegrativeStats/intFRT")

# If the default branch lacks the adaptive argument, install the feature branch.
if (!"adaptive" %in% names(formals(intFRT::ec_borrow)))
  pak::pkg_install("IntegrativeStats/intFRT@feature/adaptive-csb")

# To reproduce a specific revision, replace SHA with its commit ID.
# pak::pkg_install("IntegrativeStats/intFRT@SHA")

# From the root of a local checkout, use the following command.
# pak::local_install(".", upgrade = FALSE)
```

Restart R after installation.

## Fisher randomization tests with CSB

CSB uses the observed data to decide which ECs to borrow. The `adaptive`
argument controls how `ec_borrow()` chooses the selection threshold.

- With `adaptive = TRUE`, the function chooses a threshold from
  `gamma.grid` for the observed assignment and again for each reassignment.
- With `adaptive = FALSE` (the default), the function uses the
  prespecified `gamma.select` throughout.

In both cases, the FRT repeats EC selection and model fitting for each
reassignment. Outcomes and EC data stay fixed.

With `adaptive = TRUE`, `frt` reports three tests of the same sharp null.
Each uses a different estimate as its statistic. For `method = "CfAIPW"`,
these are the no-borrowing (NB) estimate, the full-borrowing (FB) AIPW
estimate and the CSB estimate. Set `method = "CfACW"` to use ACW for
both FB and CSB.

Both examples use `seed` for the conformal folds and `fisher.seed` for
the treatment assignments. Set `n.fisher = 0L` for estimation alone.
With ten draws, the smallest possible FRT p-value is 1/11.
For an analysis, use more draws and check the Monte Carlo standard errors.

### Toy data and model formulas

```r
library(intFRT)
data("intFRTToy", package = "intFRT")
```

`intFRTToy.rct` contains 50 participants in each trial arm.
`intFRTToy.ec` contains 50 external controls. Both data frames
include the continuous outcome `Y`, the treatment indicator `A`
(0 for control, 1 for treatment) and two baseline covariates, `X1` and `X2`.

Pass the trial first and the ECs second to `dataInput()`. The ECs must
all be controls. You may omit their treatment column, which defaults to
zero. Both data frames must include the outcome and model covariates.

| Formula | Role in the examples |
| --- | --- |
| `outcome` | Model the outcome given treatment and baseline covariates. |
| `ps` | Model the treatment probability in the trial. `A ~ 1` uses a common probability. |
| `ss` | Specify covariates for trial participation or calibration weighting. |
| `cf` | Specify the covariates used to compute conformal scores. |

With an intercept-only sampling model (`ss = ~ 1`), CW, ACW and CfACW
assign equal calibration weights to the borrowed controls.

### Continuous outcome

We estimate the mean treatment effect in the trial population.
The default score for CV+ is the absolute residual (`"AR"`). Other
continuous scores are `"localAR"` and `"CQR"`. For example, set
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
print(fit_cont)
fit_cont$gamma.select
fit_cont$id.sel
fit_cont$grid
fit_cont$frt
fit_cont$fallback$ec.residual.df$count

# Read the selected threshold for each randomization.
fit_cont$grid$gamma[fit_cont$permutations[, "index"]]
```

The observed fit selects a threshold of 0.8 and borrows 6 of the 50 ECs.
The printed `ess.sel` is the effective sample size of the weighted control
group minus the number of trial controls, truncated at zero. It can be zero even when
`n.sel` is positive.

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

The horizontal axis shows the sampling score, the estimated probability
of trial participation given the covariates. Blue points mark selected
ECs, red points mark unselected ECs and gray points mark trial controls.

![External controls selected for the mean difference](man/figures/README-unnamed-chunk-11-1.png)

### Binary outcome

For illustration, define the event as `Y > 1` in both data sources.
We use the risk difference for both threshold selection and the FRT.
For this binary outcome, CSB uses CV+ with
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
print(fit_bin)
fit_bin$gamma.select
fit_bin$id.sel
fit_bin$grid
fit_bin$frt
fit_bin$fallback$count
fit_bin$grid$gamma[fit_bin$permutations[, "index"]]
```

The observed fit selects a threshold of 0.6 and borrows 8 ECs.
The printed estimates include the risk difference, risk ratio and odds
ratio. Only the risk difference enters threshold selection and the FRT.

`fit_bin$fallback$count` counts reassignments in which either outcome
label had fewer than three randomized controls, the default minimum for
calibration. In these draws CSB skips tuning, records a threshold of 1
and uses no borrowing. Full borrowing still uses all ECs.

```r
set.seed(731)
plot(fit_bin, data.rct = binary[[1L]], data.ec = binary[[2L]])
```

Compare the fitted event probabilities for trial controls alone and for
trial controls pooled with the selected ECs across the sampling score.

![External controls selected for the risk difference](man/figures/README-unnamed-chunk-17-1.png)

### Reading the results

- `gamma.select` gives the selected threshold for the observed assignment.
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
  The `p.value` column from `print()` gives the Wald p-value.
- `permutations` records the three effect estimates and the index of the
  selected threshold for each draw.

See `?ec_borrow` for scoring options and the paired variance
correction, and [NEWS](NEWS.md) for changes to selection at ties.
