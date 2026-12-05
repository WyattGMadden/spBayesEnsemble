
<!-- README.md is generated from README.Rmd. Please edit that file -->

# spBayesEnsemble

<!-- badges: start -->

[![R-CMD-check](https://github.com/WyattGMadden/spBayesEnsemble/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/WyattGMadden/spBayesEnsemble/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**spBayesEnsemble** R package provides functions for fitting and
prediction of Bayesian ensembles with spatially varying
covariate-dependent weights.

The user inputs $M$ member models (estimates and standard deviations for
each unique time/space combination) and spatial covariates for weight
dependence. Spatial weight dependence can be modeled as a Gaussian
Process (GP) or a Nearest Neighbor Gaussian process (NNGP) for
scalability over large numbers of locations and fine-scale prediction
grids. Pólya-Gamma data augmentation provides conjugate Gibbs updates
for the weights, which improves computational efficiency.

## Installation

You can install the development version of **spBayesEnsemble** from
GitHub:

``` r
remotes::install_github("WyattGMadden/spBayesEnsemble")
```

## The model

For observation $i$ at location $s_i$, with member predictive means
$`\hat{y}_{im}`$ and standard deviations $`\hat{\sigma}_{im}`$
($m = 1, \dots, M$):

``` math
p(y_i) = \sum_{m=1}^{M} w_m(s_i)\,
\mathcal{N}\!\left(y_i \mid \hat{y}_{im} + \delta(s_i),\; \hat{\sigma}^2_{im}\right)
```

The weights are built by stick-breaking:

``` math
\begin{aligned}
w_1(s) &= v_1(s), \\
w_m(s) &= v_m(s) \prod_{k \lt m} \bigl(1 - v_k(s)\bigr), \qquad 1 \lt m \lt M, \\
w_M(s) &= \prod_{k \lt M} \bigl(1 - v_k(s)\bigr),
\end{aligned}
```

where, for $j = 1, \dots, M-1$,

``` math
\mathrm{logit}\, v_j(s) = \mathbf{x}(s)^\top \boldsymbol{\beta}_j + u_j(s) + \epsilon_j(s),
\qquad u_j \sim \mathrm{GP}\!\left(0, \tau^2 K_\rho\right),
\qquad \epsilon_j(s) \sim \mathcal{N}(0, \tau^2_\epsilon).
```

- $\mathbf{x}(s)$ holds optional location-level covariates for the
  weights (`X`).
- $K_\rho$ is an exponential (default), Matérn, or user-supplied
  covariance function (`covariance`, `matern_nu`, `covariance_kernel`).
- $\delta(s)$ is an optional spatial intercept shared by all members
  (`intercept = TRUE`), with
  $\delta \sim \mathrm{GP}(0, \tau^2_\delta K_{\rho_\delta})$. It
  corrects spatially varying bias common to every member, and it is set
  to 0 when `intercept = FALSE`.
- The weights vary in space only. Repeated observations at a location
  (for example, different days at one monitor) share the same weights.

## Example data

The package includes two example datasets of daily PM<sub>2.5</sub> over
the Atlanta metropolitan area:

``` r
library(spBayesEnsemble)

dim(atl_aqs)
#> [1] 6231   26
dim(atl_grid)
#> [1] 30027    25
```

- **`atl_aqs`** contains daily PM<sub>2.5</sub> at 37 EPA Air Quality
  System (AQS) monitors, 2003–2005. Each row is one monitor-day. The
  ensemble is fitted to this data.
- **`atl_grid`** contains 2400 grid cells (12 km) for June 2004. Each
  row is one cell-day, and only cell-days with satellite AOD are
  included. The ensemble predicts onto this data.

Both datasets include coordinates (`x`, `y`, in km), land-use and
meteorological covariates, and the predictive mean (`*_model_estimate`)
and standard deviation (`*_model_sd`) from three member models:

| Member | Model |
|----|----|
| `cmaqgrm` | GRM downscaler with CMAQ chemical transport model output as the primary predictor ([ensembleDownscaleR](https://github.com/WyattGMadden/ensembleDownscaleR)) |
| `modisgrm` | GRM downscaler with MODIS aerosol optical depth (AOD) as the primary predictor |
| `bart` | Bayesian additive regression trees (BART, via `dbarts`) on all covariates and coordinates |

In `atl_aqs`, the member predictions are **out of sample**. They come
from 10-fold spatial cross-validation, with folds assigned by monitor,
so each monitor’s predictions come from models that never saw that
monitor. Fitting the ensemble to these out-of-fold predictions, as in
stacking, keeps the weights from favoring members whose in-sample fit
overstates their accuracy, as is common for flexible models like BART.

Member model predictions in `atl_grid` are from models fit on all
monitor data and predicted onto the grid. The data are from the Atlanta
example data in ensembleDownscaleR ([Madden et al.,
2025](https://doi.org/10.3390/rs17111941)).

The map below shows each member’s predictions for one day (June 11,
2004) with monitor observations plotted as circles.

<img src="man/figures/README-plot-data-day-1.png" alt="" width="100%" />

## Preparing member predictions from user data

The ensemble is fitted to out-of-sample member predictions, made with
spatial cross-validation. To prepare similar inputs for one’s own data,
for each member model:

1.  Assign monitors to folds.
2.  For each fold, fit the member on the other folds and predict the
    held-out monitors, keeping both the predictive mean and SD.
3.  Refit the member on all monitors and predict at the prediction grid
    locations for `pg_pred()`.

``` r
# pseudocode: fit_model() and predict_model() stand in for any member model. 
# Repeat for each member.

fold <- sample(rep(1:10, length.out = max(dat$space_id)))[dat$space_id]

for (k in 1:10) {
  train <- fold != k
  fit <- fit_model(dat[train, ])
  p <- predict_model(fit, newdata = dat[!train, ])
  dat$my_model_estimate[!train] <- p$mean
  dat$my_model_sd[!train] <- p$sd
}
```

`p$mean` and `p$sd` are the predictive mean and SD for each held-out
observation. For a Bayesian member, these are the mean and SD of the
posterior predictive distribution. For a frequentist member, they are
the point prediction and the standard error of prediction.

The
[ensembleDownscaleR](https://github.com/WyattGMadden/ensembleDownscaleR)
R package, which fits the GRM downscalers used as members in the example
data, can handle parts of this: `create_cv(..., type = "spatial")`
assigns monitors to folds (step 1) for any member, and for GRM members,
`grm_cv()` uses those folds to return the out-of-sample means and SDs
(step 2).

`pg_ensemble()` requires every member’s mean and SD for every
observation. Drop observations with a missing value in `model_est` or
`model_sd`, then renumber `space_id` so it runs `1, ..., S` with no
gaps.

## Fitting the ensemble

`pg_ensemble()` fits the model with MCMC. Inputs live at two levels:

| Argument | Size | Description |
|----|----|----|
| `y` | N | Observed outcome |
| `model_est` | N × M | Member predictive means, one column per member |
| `model_sd` | N × M | Member predictive SDs, **in the same column order as `model_est`** |
| `space_id` | N | Location ID for each observation: integers `1, ..., S` with no gaps |
| `coords` | N × 2 | Coordinates, with columns named `x` and `y` |
| `X` | **S × P** | Weight covariates, **one row per unique location, sorted by `space_id`**. Include a column of 1s for an intercept |
| `model_names` | M | Optional labels for the members. They can be anything, but must follow the column order of `model_est`/`model_sd` |

N is the number of observations, S the number of unique locations, M the
number of member models, and P the number of weight covariates.

Here we use elevation as a covariate for the weights:

``` r
set.seed(1)

# location-level covariates: one row per monitor, sorted by space_id
X_elev <- unique(atl_aqs[, c("space_id", "elevation")])
X_elev <- X_elev[order(X_elev$space_id), ]

pg_fit <- pg_ensemble(
  y = atl_aqs$pm25,
  model_est = atl_aqs[, c("cmaqgrm_model_estimate",
                         "modisgrm_model_estimate",
                         "bart_model_estimate")],
  model_sd = atl_aqs[, c("cmaqgrm_model_sd",
                        "modisgrm_model_sd",
                        "bart_model_sd")],
  X = cbind(1, X_elev$elevation),
  space_id = atl_aqs$space_id,
  coords = atl_aqs[, c("x", "y")],
  n_iter = 1000,
  burn = 500,
  model_names = c("cmaqgrm", "modisgrm", "bart"),
  verbose = FALSE
)
```

`pg_fit` is a list of posterior draws. For example, `weights_all` is an
M × S × iterations array of weights at the monitors, and `rho`, `tau2`,
and `tau2_eps` hold the GP range, GP variance, and nugget variance. Set
`nngp = TRUE` (with `number_neighbors`) to use an NNGP when S is large.

Posterior mean weights at the monitors:

<img src="man/figures/README-plot-fit-weights-1.png" alt="" width="100%" />

## Predicting at new locations

`pg_pred()` kriges the weights (and $\delta(s)$, if fitted) to new
locations and combines the members’ predictive distributions there. The
inputs follow the same rules as `pg_ensemble()`: `space_id`, `coords`,
`model_est`, and `model_sd` have one row per prediction, and `X` has one
row per unique prediction location, sorted by `space_id`.

If the column names of `model_est` include all of `pg_fit$model_names`,
columns are matched by name. Otherwise, as here, they are taken **in the
order used for fitting**.

``` r
X_elev_pred <- unique(atl_grid[, c("space_id", "elevation")])
X_elev_pred <- X_elev_pred[order(X_elev_pred$space_id), ]

pred <- pg_pred(
  pg_fit = pg_fit,
  X = cbind(1, X_elev_pred$elevation),
  space_id = atl_grid$space_id,
  coords = atl_grid[, c("x", "y")],
  model_est = atl_grid[, c("cmaqgrm_model_estimate",
                          "modisgrm_model_estimate",
                          "bart_model_estimate")],
  model_sd = atl_grid[, c("cmaqgrm_model_sd",
                         "modisgrm_model_sd",
                         "bart_model_sd")]
)
```

The result has one row per row of `atl_grid`. It contains the ensemble
mean (`pred`) and SD (`pred_sd`), the posterior mean weight for each
member (`<model_name>_weight`), and, for intercept fits, the kriged
shared intercept (`delta`):

``` r
head(pred)
#>        space_id        x        y     pred  pred_sd cmaqgrm_weight
#> 118914       35 1189.936 978.6857 12.35995 4.616903      0.1097714
#> 119465       36 1201.944 978.4945 12.16045 4.417586      0.1098809
#> 119993       37 1213.861 978.3067 12.22354 4.632151      0.1234611
#> 120964       38 1225.780 978.1348 11.87688 4.586577      0.1232063
#> 121451       39 1237.717 977.8687 11.56301 4.610297      0.1227445
#> 123411       42 1273.529 977.2763 11.80835 4.725118      0.1174797
#>        modisgrm_weight bart_weight
#> 118914       0.6354998   0.2547288
#> 119465       0.6387391   0.2513800
#> 119993       0.6102032   0.2663357
#> 120964       0.6234887   0.2533049
#> 121451       0.6168359   0.2604196
#> 123411       0.6062629   0.2762574
```

By default, prediction draws include the nugget $\epsilon_j(s)$, which
gives the full predictive distribution of the weights. Use
`include_nugget = FALSE` for smoother weight surfaces for mapping. Use
`pg_weight_pred()` for the full posterior draws of the kriged weights.

Kriged weight surfaces on the grid (constant over time):

<img src="man/figures/README-plot-grid-weights-1.png" alt="" width="100%" />

Ensemble prediction and predictive SD for June 11, 2004:

<img src="man/figures/README-plot-grid-pred-1.png" alt="" width="100%" />
