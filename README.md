<h5>
Development Level: <span style="color:orange">Beta</span>
</h5>

# intFRT

The goal of **intFRT** is to **int**egrate randomized controlled trials
(RCTs) with external controls (ECs) in hybrid controlled trials,
harnessing Fisher randomization tests (**FRT**) and Conformal Selective
Borrowing (CSB). It enhances the statistical efficiency of average
treatment effect (ATE) estimation and inference while ensuring valid
hypothesis testing. Key features include:

🎲 **Fisher Randomization Tests (FRT)**: Ensures strict control of the
Type I error rate in hybrid controlled trials.

🧲 **Conformal Selective Borrowing (CSB)**: Serves as both an ATE
estimator and a test statistic for FRT, selectively borrowing comparable
ECs to reduce hidden bias and enhance statistical power.

⚙️ **Adaptive Selection Threshold**: Dynamically determines the
selection threshold for CSB.

📊 **Flexible Estimator Options**: Offers No Borrowing and various EC
borrowing estimators (IPW, staIPW, CW, OM, AIPW, ACW) with inference
results based on asymptotic normality. These estimators can also be used
as test statistics in FRT.

## Installation

You can install the development version of intFRT from
[GitHub](https://github.com/) with:

    # install.packages("devtools")
    devtools::install_github("IntegrativeStats/intFRT")

## Example

This example illustrates the use of the Fisher Randomization Test (FRT)
and Conformal Selective Borrowing methods in hybrid controlled trials.

### Toy example data of hybrid controlled trial

    data("intFRTToy", package = "intFRT")

Loading the dataset creates two `data.frame` objects in the environment:

-   `intFRTToy.rct`, which mimics data collected from a randomized
    clinical trial (RCT), and
-   `intFRTToy.ec`, which mimics an external controls (EC) data set.

Each data set contains the following variables:

-   **Y**: Continuous outcome.
-   **X1**, **X2**: Continuous covariates.
-   **A**: Binary treatment indicator (0 = controls, 1 = treatment).

The RCT data set contains 100 participants; the EC dataset includes 50.
Below are the summary statistics for both datasets.

    summary(intFRTToy.rct)

           Y                 A             X1                 X2         
     Min.   :-1.4587   Min.   :0.0   Min.   :0.009496   Min.   :0.02221  
     1st Qu.: 0.7257   1st Qu.:0.0   1st Qu.:0.199980   1st Qu.:0.32333  
     Median : 1.5839   Median :0.5   Median :0.386883   Median :0.55801  
     Mean   : 1.5376   Mean   :0.5   Mean   :0.437497   Mean   :0.53776  
     3rd Qu.: 2.3273   3rd Qu.:1.0   3rd Qu.:0.666687   3rd Qu.:0.75833  
     Max.   : 4.7679   Max.   :1.0   Max.   :0.992150   Max.   :0.99874  

    summary(intFRTToy.ec)

           Y                  A           X1                X2          
     Min.   :-10.6078   Min.   :0   Min.   :0.03546   Min.   :0.003282  
     1st Qu.: -8.6755   1st Qu.:0   1st Qu.:0.27943   1st Qu.:0.267118  
     Median : -4.1898   Median :0   Median :0.49986   Median :0.481593  
     Mean   : -4.0266   Mean   :0   Mean   :0.52165   Mean   :0.463336  
     3rd Qu.:  0.6216   3rd Qu.:0   3rd Qu.:0.78394   3rd Qu.:0.695635  
     Max.   :  3.0995   Max.   :0   Max.   :0.99460   Max.   :0.951829  

As required by the methods in this package, the RCT data includes both
treatment arms, while the EC data includes only control participants.
This constraint is strictly enforced in all functions.

<br><br>

### `dataInput()`

The intFRT package supports a variety of estimators that rely on
model-based adjustments, including outcome modeling, propensity score
adjustment, and sampling/conformal score modeling. To streamline input
preparation, the dataInput() function provides a unified interface for
specifying the analysis data and associated model formulas.

This interface ensures consistent internal representation of models and
covariates, and allows users to specify as much or as little as needed;
the estimator will handle defaults gracefully.

<br><br>

To prepare data for `ec_borrow()`, we construct:

    data_objects <- dataInput(
      RCT = intFRTToy.rct, 
      EC = intFRTToy.ec, 
      models = list(
        outcome = Y ~ X1 + X2,
        ps      = A ~ 1,
        ss      = ~ X2,
        cf      = ~ X1 + X2
      )
    )

    Warning: no treatment variable in `outcome.model`; assumed HTE ~ A

<div style="background:#fffbe6; padding:10px; margin:; border: 1px solid #ddd;""> 
<strong>Note:</strong> If the outcome model does not include a treatment term, 
<code>dataInput()</code> will augment it internally with a minimal contrast term. 
This ensures consistency for packages that require treatment-aware regression, 
but does not affect the estimators implemented in <code>intFRT</code>, 
which use only the main effects component. </div>

<br><br>

### Adaptive selection threshold

`compute_ada_gamma()` estimates the optimal CSB threshold *γ* by
minimizing the empirical mean squared error (MSE) of the treatment
effect estimator, using resampling across a specified grid of *γ*
values.

    ada_g <- compute_ada_gamma(data_objects[[1L]], data_objects[[2L]], n.rep.gamma = 10)
    ada_g

<pre> Loading required package: foreach

Loading required package: rngtools

$selected
[1] 0.3

$mse.hat
         0        0.1        0.2        0.3        0.4        0.5        0.6 
0.02672748 0.02184013 0.02775229 0.01899186 0.03561075 0.06024897 0.04057908 
       0.7        0.8        0.9          1 
0.03514226 0.02827954 0.04033338 0.02473725 
 </pre>

<br><br>

#### Fisher Randomization Test with Conformal Selective Borrowing

    # FRT with 10 randomizations for illustration
    # Use a prespecified threshold for this fixed-threshold test.
    result_csb <- ec_borrow(data_objects[[1L]], data_objects[[2L]],
                            outcome.type = "cont", method = "CfAIPW",
                            n.fisher = 10L, gamma.select = 0.3)

    Running Fisher Information procedure

    print(result_csb)

    # A tibble: 1 × 8
      tau.hat sd.hat ci.lower ci.upper  p.value n.sel ess.sel FRT_p.value
        <dbl>  <dbl>    <dbl>    <dbl>    <dbl> <int>   <dbl>       <dbl>
    1    1.28  0.169    0.949     1.61 3.93e-14    19       0      0.0909

    # View IDs of borrowed external controls
    result_csb$id.sel

     [1]  2  3  4  5  6  8  9 10 12 13 15 16 18 19 20 22 23 24 25

### Visualize borrowed external controls

    plot(result_csb, data.rct = data_objects[[1L]], data.ec = data_objects[[2L]])

<img src="man/figures/README-unnamed-chunk-11-1.png" width="100%" />

<br><br>

The above figure shows that Conformal Selective Borrowing discards
incomparable ECs and borrows most of the comparable ones, except for a
few suspicious ones.

### Binary Outcome

    # arbitrary adjustment of continuous Y to binary encoding
    intFRTToy.ec$binaryY <- as.integer(intFRTToy.ec$Y > median(intFRTToy.ec$Y))
    intFRTToy.rct$binaryY <- as.integer(intFRTToy.rct$Y > quantile(intFRTToy.rct$Y, prob = 0.6))

    # new dataInput objects
    data_objects <- dataInput(
      RCT = intFRTToy.rct, 
      EC = intFRTToy.ec, 
      models = list(
        outcome = binaryY ~ X1 + X2,
        ps      = A ~ 1,
        ss      = ~ X2,
        cf      = ~ X1 + X2
      )
    )

    Warning: no treatment variable in `outcome.model`; assumed HTE ~ A

#### Adaptive selection threshold

Note that the adaptive procedure for binary outcomes is based on only
the risk difference.

    ada_g <- compute_ada_gamma(data_objects[[1L]], data_objects[[2L]], 
                               outcome.type = "bin",
                               n.rep.gamma = 10,
                               cf.regressor = Regressor("NN", list(k = 1)),
                               cf.control = list(score = "NN", label.conditional = TRUE))
    ada_g

<pre> $selected
[1] 0.5

$mse.hat
          0         0.1         0.2         0.3         0.4         0.5 
0.005906106 0.006128825 0.018411877 0.012577371 0.007621129 0.003994368 
        0.6         0.7         0.8         0.9           1 
0.005891454 0.006715585 0.006798972 0.012897547 0.007271411 
 </pre>

<br><br>

#### Adaptive RD analysis with a Fisher randomization test

For binary outcomes, `ec_borrow_adaptive()` selects the smallest threshold
minimizing an analytic risk criterion. It retains controls with conformal
p-values strictly above the threshold. Each complete randomization repeats
selection and tuning. The example uses ten draws for illustration.

    fit <- ec_borrow_adaptive(data_objects[[1L]], data_objects[[2L]],
                              n.fisher = 10L, seed = 1234, fisher.seed = 2026)
    fit$gamma.select
    fit$id.sel
    fit$grid
    fit$frt
    fit$fallback$count

The criterion corrects the squared difference from no borrowing for the
paired variance, truncates at zero and adds the estimated RD variance.
See `?ec_borrow_adaptive` for the fallback rules and output fields.

#### Fisher randomization test with a fixed threshold

The resampling procedure in `compute_ada_gamma()` above is separate.
For a fixed-threshold test with `ec_borrow()`, specify the threshold
before examining treatment effects. The example uses 0.5.

    result_csb <- ec_borrow(data_objects[[1L]], data_objects[[2L]],
                            outcome.type = "bin", method = "CfAIPW",
                            n.fisher = 10L, gamma.select = 0.5,
                            cf.regressor = Regressor("NN", list(k = 1)),
                            cf.control = list(score = "NN", label.conditional = TRUE))

    Running Fisher Information procedure

    print(result_csb)

    # A tibble: 3 × 9
      tau   tau.hat sd.hat ci.lower ci.upper p.value n.sel ess.sel FRT_p.value
      <chr>   <dbl>  <dbl>    <dbl>    <dbl>   <dbl> <int>   <dbl>       <dbl>
    1 RD      0.268 0.0853    0.101    0.436 0.00165    24    23.8      0.0909
    2 RR      1.91  0.411     1.25     2.91  0.00278    24    23.8      0.0909
    3 OR      3.08  1.15      1.49     6.39  0.00249    24    23.8      0.0909

    # View IDs of borrowed external controls
    result_csb$id.sel

     [1]  2  6  9 11 13 15 16 18 20 21 23 26 27 28 30 32 33 34 38 41 45 47 48 50

### Visualize borrowed external controls

    plot(result_csb, data.rct = data_objects[[1L]], data.ec = data_objects[[2L]])

<img src="man/figures/README-unnamed-chunk-17-1.png" width="100%" />

<br><br>
