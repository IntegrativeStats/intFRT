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

Install the latest version from GitHub. The defaults described here apply
from intFRT 0.3.0.9004 onward.

```r
# install.packages("pak")
pak::pkg_install("IntegrativeStats/intFRT")

# Until the update reaches the default branch, use the PR branch.
if (packageVersion("intFRT") < "0.3.0.9004")
  pak::pkg_install("IntegrativeStats/intFRT@feature/adaptive-csb")

# To reproduce a specific revision, replace SHA with its commit ID.
# pak::pkg_install("IntegrativeStats/intFRT@SHA")

# From the root of a local checkout, use the following command.
# pak::local_install(".", upgrade = FALSE)
```

Restart R after installation. This example also uses `MatchIt` for
matching. Install `cowplot` to reproduce the two-panel figure.

```r
install.packages(c("MatchIt", "cowplot"))
```

## Example · Three-year survival in a simulated lung cancer trial

What is the difference in the probability of surviving beyond three years
between treatment and control in the trial population? We compare estimates
using trial data alone, all matched ECs and the ECs selected by CSB.

[Run the complete R example, including the figure](inst/examples/lungcancer.R).
For a continuous outcome, see the [package tutorial](vignettes/main_tutorial.Rmd#continuous-outcome).

### 1. Prepare the trial and external controls

The `lungcancer` data contain a simulated randomized trial (C9633) and
an external cohort (EHR). We keep all 335 trial participants and the
11,700 untreated external participants. Restricting age and tumor size to
the trial ranges leaves 9,379 ECs. We match one EC to each trial
participant without replacement, matching exactly on histology.

The recorded `survtime` is subject to right censoring. For this simulated
example, `lungcancer_truth` supplies the uncensored time under the treatment
each person received. We use it only to define three-year survival after
matching. This example requires a known binary outcome for each participant.

```r
library(intFRT)
data("lungcancer", package = "intFRT")
data("lungcancer_truth", package = "intFRT")

# Keep the whole trial and only untreated external participants.
d <- subset(lungcancer, cohort == "C9633" | (cohort == "EHR" & treat == 0),
            select = c(patid, cohort, treat, sex, age, race, hist, tsize))
d$trial <- as.integer(d$cohort == "C9633")
rct <- subset(d, trial == 1)
d <- subset(d, age >= min(rct$age) & age <= max(rct$age) &
               tsize >= min(rct$tsize) & tsize <= max(rct$tsize))

# Match each trial participant to one EC of the same histology.
m <- MatchIt::matchit(
  trial ~ sex + age + race + hist + tsize, data = d,
  method = "nearest", distance = "glm", exact = ~ hist, replace = FALSE
)
matched <- d[m$weights > 0, ]

# Use the simulated survival time under the treatment actually received.
i <- match(matched$patid, lungcancer_truth$patid)
stopifnot(!anyNA(i), !anyDuplicated(lungcancer_truth$patid))
years <- with(lungcancer_truth, ifelse(matched$treat == 1, T1[i], T0[i]))
matched$alive3 <- as.integer(years > 3)
rct <- subset(matched, trial == 1)
ec <- subset(matched, trial == 0)
```

### 2. Estimate the risk difference and run the FRT

Pass the trial first and the matched ECs second to `dataInput()`.
Here `treat` is 1 for chemotherapy and 0 for observation. The five
baseline covariates are sex, age, race, histology and tumor size.

| Formula | Role in this example |
| --- | --- |
| `outcome` | Model three-year survival given treatment and covariates. |
| `ps` | Use a common treatment probability within the randomized trial. |
| `ss` | Model trial participation given the covariates. |
| `cf` | Compute nearest-neighbor distances using the five covariates. |

CSB uses the data to select ECs. The `adaptive` argument controls how
the selection threshold is chosen. With `adaptive = TRUE`, `ec_borrow()`
selects a threshold from `gamma.grid` and repeats the choice for each
treatment reassignment. With `adaptive = FALSE` (the default), it uses
the prespecified `gamma.select` throughout. In both cases the FRT repeats
EC selection and model fitting.

Both settings default to ten-fold CV+. For this binary outcome, each EC
is scored by the distance to its nearest training control with the same
outcome. Only held-out controls with that outcome enter its rank.
For continuous outcomes, the default is conformalized quantile regression
(CQR) with a quantile forest. To use the previous absolute residual score,
set `cf.control = list(score = "AR")`. See [NEWS](NEWS.md) for other
changes to earlier defaults.

```r
models <- list(
  outcome = alive3 ~ (sex + age + race + hist + tsize) * treat,
  ps = treat ~ 1,
  ss = ~ sex + age + race + hist + tsize,
  cf = ~ sex + age + race + hist + tsize
)
binary <- dataInput(rct, ec, models = models)
fit_bin <- ec_borrow(
  binary[[1]], binary[[2]], outcome.type = "bin",
  method = "CfAIPW", adaptive = TRUE, gamma.grid = (0:10) / 10,
  n.fisher = 10L, seed = 1234, fisher.seed = 2026
)
print(fit_bin)
fit_bin$gamma.select
length(fit_bin$id.sel)
fit_bin$frt
```

The printed estimates include the risk difference, risk ratio and odds
ratio. Threshold selection and the FRT use the **risk difference**.
The CSB estimate is **6.69 percentage points**, compared with 5.68 for
no borrowing (NB) and 9.78 for full borrowing (FB).

### 3. See which controls were selected

The upper panel shows the outcomes of 168 trial controls and 335 matched
ECs. The groups are offset vertically for readability. The horizontal
axis shows the sampling score, the estimated probability of trial
participation given the covariates.

The lower panel shows the conformal p-value for each EC. CSB compares
participants with the same outcome using all five covariates. Two points
can therefore look close in the upper panel and have different scores.
The selected threshold is **0.4**. The **202 ECs** strictly above the
dashed line are selected. The three ECs exactly on the line are excluded.

![Three-year survival and EC conformal p-values by sampling score. The 202 selected ECs have p-values above 0.4.](man/figures/lungcancer-csb.png)

[Reproduce this figure](inst/examples/lungcancer.R) or use the built-in
`plot(fit_bin, data.rct = binary[[1]], data.ec = binary[[2]])` to compare
fitted event probabilities with and without the selected ECs.

### 4. Inspect the results

- `fit_bin$grid` shows the risk difference and estimated mean squared
  error (`corrected`) at each threshold. The smallest minimizer wins.
- `fit_bin$id.sel` gives the selected row indices in the prepared EC data.
  Here all rows are complete, so `ec$patid[fit_bin$id.sel]` gives the IDs.
- `fit_bin$frt` reports two-sided randomization tests of the same sharp
  null using NB, FB and CSB. The `p` column gives the FRT p-value.
  The `p.value` column from `print()` gives the Wald p-value.
- `fit_bin$permutations` stores each reassigned estimate and threshold index.
  `seed` controls the conformal folds and `fisher.seed` the treatment
  assignments. During reassignment, the matched cohort and outcomes stay fixed.

The ten randomizations above keep the example quick. With only ten draws,
the smallest possible FRT p-value is 1/11. For a longer run, set
`n.fisher = 1000L` and check the Monte Carlo standard errors (`mcse`).
Set `n.fisher = 0L` for estimation alone.

For calibration weights, change `method` to `"CfACW"`. The FB comparison
then uses ACW. See `?ec_borrow` for scoring options, the paired variance
correction and the rules for falling back to NB. See [NEWS](NEWS.md)
for changes to selection at ties.
