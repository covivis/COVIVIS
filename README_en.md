[![MIT License](https://custom-icon-badges.herokuapp.com/badge/license-MIT-8BB80A.svg?logo=law&logoColor=white)](LICENSE)
[![R](https://custom-icon-badges.herokuapp.com/badge/R-198CE7.svg?logo=R&logoColor=white)]()
[![COVIVIS](https://img.shields.io/badge/COVIVIS-v2.0.0-CCCCCC?link=https%3A%2F%2Fcovivis.soken.ac.jp%2F)](https://covivis.soken.ac.jp/)

# COVIVIS: Functions for Epidemiological and Wastewater Data Analysis

<p align="center">
  <img src="COVIVIS_logo.png" alt="COVIVIS logo" width="640">
</p>

[日本語](README.md) · [Basic example](#basic-example)

[Version 2 · COVIVIS_R_Functions_20261202.R](COVIVIS_R_functions_v2_20261210/COVIVIS_R_Functions_20261202.R) provides R functions for reconstructing onset dates from reports, fitting linear regressions, and using a shedding profile model (SPM) to predict wastewater viral concentrations or estimate infection counts from those concentrations.

## Previous versions

[Version 1 (October 6, 2025)](./COVIVIS_R_functions_v1_20251006/) includes the earlier R script and an [English README](./COVIVIS_R_functions_v1_20251006/README_en.md).

## Requirements

Set your working directory to the repository root containing this README. Install any missing packages before the first run.

```r
# install.packages(c("dplyr", "magrittr", "nleqslv", "nloptr"))
library(dplyr)
library(magrittr)
library(nleqslv)
library(nloptr)
source("COVIVIS_R_functions_v2_20261210/COVIVIS_R_Functions_20261202.R")
```

Onset reconstruction requires `nleqslv`. The daily report function `generate_onset()` also uses `dplyr` and `magrittr`. Inverse estimation with the SPM requires `nloptr`.

## Data format

Use a two-column `data.frame` sorted by date, with one row per date. Name the first column `date` (class `Date`) and supply numeric values on the original scale in the second column.

| Argument | Second column | Date |
| --- | --- | --- |
| `reporteddata` | Nonnegative integer case count | Report date |
| `sentineldata` | Weekly reports per sentinel site (decimals allowed) | Week ending date |
| `epidemicdata` | Nonnegative infection or onset count | Calendar date or week ending date |
| `sewagedata` | Positive viral concentration (column name `virus`) | Sampling date |
| `xdata`, `ydata` | Positive values for regression | Dates common to both series |

### Weekly data and missing weeks

**For weekly epidemiological data, specify `input = "weekly"` for both SPM fitting and forward prediction.** The default `"daily"` leaves gaps in the daily series unfilled. Keep wastewater observations on their sampling dates.

1. Each row covers seven days including the reporting period end date. End dates must be separated by multiples of seven days.
2. Missing rows and internal `NA` values are filled by linear interpolation between observed weekly values. The first and last weeks must have observed values.
3. When end dates are 21 days apart, the two intervening weeks are filled first. **Each observed or interpolated weekly value is divided by seven.** Split multiweek totals into individual weeks before using these functions.

The SPM converts these daily averages into a daily series using the selected method.

| `method` | Daily conversion |
| --- | --- |
| `"linear"` | Interpolate linearly between approximate week midpoints (default) |
| `"constant"` | Repeat the daily average for seven days to preserve each weekly total |
| `"linear_report"` | Interpolate linearly between week ending dates |

With either linear method, summing the daily values over a week may yield a different total from the original weekly value.

## Function calls in onset reconstruction and SPM

Each indented function is called by its parent. The two functions separated by a slash share the same calls. Base R and external package calls are omitted.

```text
generate_onset()
  └─ find_me_from_sd()

generate_onset_sentinel()
  ├─ preprocess_sentinel()
  └─ find_me_from_sd()

paramEstimBySPM() / makeObjectiveSPM()
  ├─ prepareSPM()
  │    ├─ dailyDataWeekly()
  │    │    ├─ preprocess_sentinel() (weekly input only)
  │    │    └─ dayNumber()
  │    └─ cleanData()
  │         └─ dayNumber()
  └─ evaluateSPM()

virus_prediction_by_SPM()
  ├─ dailyDataWeekly()
  │    ├─ preprocess_sentinel() (weekly input only)
  │    └─ dayNumber()
  └─ dayNumber()

infected_prediction_by_SPM()
  └─ No calls to other functions in this file
```

For weekly input, fitting and forward prediction both use `dailyDataWeekly()` to fill missing weeks via `preprocess_sentinel()`. Inverse estimation takes the fitted parameters as arguments and uses the wastewater sampling dates directly.

## Functions

### 1. Back-projecting Disease Onset from Report Dates

#### `find_me_from_sd(xmean, xsd)`

Numerically finds the shape and scale of a Weibull distribution from the mean (`xmean`) and standard deviation (`xsd`) of reporting delay.

- **Returns**: `c(shape, scale)`
- **Used by**: `generate_onset()` and `generate_onset_sentinel()`


#### `generate_onset(reporteddata, xmu, xsd)`

Uses Monte Carlo back-projection with a Weibull reporting-delay distribution to estimate daily onset counts from daily reported cases.

- `reporteddata`: two columns containing date and reported cases
- `xmu`, `xsd`: mean and standard deviation of reporting delay
- **Returns**: a data frame with `date` and estimated `onset`


#### `preprocess_sentinel(sentineldata)`

Validates weekly data and fills missing weeks. Returns `start_date`, `end_date`, `reported`, and `imputed`. The flag `imputed = TRUE` identifies interpolated weeks.

#### `generate_onset_sentinel(sentineldata, xmu, xsd, output = c("daily", "weekly", "both"))`

Preprocesses weekly reports, distributes each value evenly across seven days, and simulates onset dates using the mean `xmu` and standard deviation `xsd` of the reporting delay in days. Daily values are scaled by 100 or 1,000 for simulation and converted back. The `"daily"` and `"weekly"` options return `date` and `onset` by day or week ending date. The `"both"` option returns a list with `daily` and `weekly` data frames.

### 2. Time-series Processing and Interval Estimation

#### `dayNumber(d)`

Converts dates to days since 1970-01-01 and passes numeric day values through.

#### `cleanData(data)`

Returns numeric `day` and `value` columns sorted by day after removing rows with nonfinite values.

#### `dailyDataWeekly(data, method = "linear", input = c("daily", "weekly"))`

Prepares `day` and `value` for the SPM using the weekly rules above. Daily input requires at least two distinct dates after filtering nonfinite values. Duplicate dates raise an error.

#### `dailyData(data, method = "linear")`

This standalone helper uses the actual interval since the preceding observation as the divisor from the second row onward when the median interval exceeds three days. The SPM uses `dailyDataWeekly()` instead.

#### `calc_ts_CI(obs, pred, n_param = 3, conf_level = 0.95)`

Uses lag-1 residual autocorrelation to adjust the degrees of freedom for the t critical value. The confidence and prediction interval half-widths use the original sample size. Supply observations and predictions on the same log scale.

- `obs`, `pred`: observed and predicted values of equal length
- `n_param`: number of estimated parameters (default: 3)
- `conf_level`: confidence level (default: 0.95)
- **Returns**: a list including `ve`, `n_eff`, `rho1`, `ci_width`, and `pi_width`

#### `plot_result_cipi(dataframe, ci, pi)`

Adds CI and PI limits to predictions on a log scale.

- `dataframe`: two columns containing date and predicted value
- **Returns**: `date`, `predicted.log`, `CI_lower`, `CI_upper`, `PI_lower`, and `PI_upper`

#### `plot_result_cipi_nonlog(dataframe, ci, pi)`

Converts base-10 log predictions and interval widths to the original scale for plotting.

- `dataframe`: two columns containing date and base-10 log prediction
- **Returns**: `date`, `predicted`, `CI_lower`, `CI_upper`, `PI_lower`, and `PI_upper`

#### `weekly_prediction(weeklyobserved, dailypredicted)`

Sums predicted daily cases over the seven days ending on each weekly observation date.

- `weeklyobserved`: weekly observations with a `date` column
- `dailypredicted`: daily predictions with `date` and `estimated_cases` columns
- **Returns**: a data frame with `date` and `pred_sum`

### 3. Regression and R-squared

#### `Rsquared_in_lm(xdata, ydata, pa, pb)`

Uses supplied regression coefficients `pa` (intercept) and `pb` (slope) to calculate SSE, SSR, SST, and two R-squared values on the base-10 log scale after matching data by date.

- **Returns**: `c(SSE, SSR, SST, R2_1, R2_2)`
- `R2_1 = 1 - SSE / SST`
- `R2_2 = SSR / SST`

#### `Rsquared(observeddata, predicteddata)`

Calculates SSE, SSR, SST, and two R-squared values from observed and predicted values. It returns an error when vector lengths differ or SST is zero.

- **Returns**: `c(SSE, SSR, SST, R2_1, R2_2)`

### 4. Linear Regression Model

#### `param_estim_by_LM(xdata, ydata)`

Fits a simple linear model, `log10(y) ~ log10(x)`, to two series matched by date. It also returns statistics needed to calculate prediction intervals.

- **Returns**: `c(intercept, slope, t_value, n, x_mean, Sxx, residual_variance, SSE, SSR, SST, R2_1, R2_2)`

#### `epi.prediction_by_LM(xdata, pa, pb, tval, num.d, xmean, sxx, uv, rsq)`

Uses the regression parameters and statistics returned by `param_estim_by_LM()` to calculate base-10 log predictions, 95% CIs, and 95% PIs for `xdata`.

- **Returns**: a data frame with `date`, `xdata`, `prediction.y`, `ci.up`, `ci.lw`, `pi.up`, and `pi.lw`
- Note: `rsq` is not used by the current implementation.

### 5. Shedding profile model (SPM)

#### `paramEstimBySPM(epidemicdata, sewagedata, sigma0 = 3, lambda_sigma = 0, mRange = c(-10, 30), sigmaRange = c(0.5001, 100), initial = c(m = 3, sigma = 3), input = c("daily", "weekly"), method = "linear")`

Fits the model using wastewater observations on dates covered by the epidemiological series. The objective is the sum of squared errors (SSE) in log10 viral concentration plus `lambda_sigma * (sigma - sigma0)^2`. L-BFGS-B optimizes `m` and `sigma`, with `v` computed analytically for each candidate pair.

- The default `lambda_sigma = 0` disables regularization. Positive values penalize deviations of `sigma` from `sigma0`.
- `mRange` and `sigmaRange` define the search bounds. `initial` sets the starting values. The width `sigma` must exceed 0.5 days.
- The function returns a list. Access its elements directly, for example with `fit$v`.

| Elements | Meaning |
| --- | --- |
| `v`, `a`, `m`, `sigma` | Peak height, `log10(v)`, peak time offset in days, and width in days |
| `SSE`, `Penalty`, `Objective`, `R2` | Residual sum of squares, penalty, their sum, and R² calculated from SSE alone |
| `ObservedDates`, `ObservedLogV`, `PredictedLogV` | Sampling dates used in fitting and corresponding observed and fitted log10 concentrations |
| `sigma0`, `lambda_sigma`, `convergence` | Regularization target and weight, and optimizer status (0 indicates success) |

To obtain interval half-widths, call `calc_ts_CI(fit$ObservedLogV, fit$PredictedLogV)` separately when observations outnumber fitted parameters and residual autocorrelation is defined.

#### `virus_prediction_by_SPM(epidemicdata, v, m, sigma, input = c("daily", "weekly"), method = "linear")`

Predicts viral concentrations from the epidemiological series. Use the same `input` and `method` as for fitting. Returns `date` and `pred.virus` on the log10 scale. Use `10^virus_pred$pred.virus` to recover concentrations in the original units.

#### `infected_prediction_by_SPM(sewagedata, est_v, est_m, est_sigma, lambda = 10^2)`

Estimates daily infection counts from the `date` and `virus` columns. Increasing `lambda` penalizes second differences of log10 infection counts more strongly and smooths the series. This setting is independent of `lambda_sigma`, which controls the shedding profile width penalty.

- `resI` — Data frame with `date` and `estimated_cases`. The estimates include the symptomatic fraction of `2/3`.
- `resV` — Vector of reconstructed concentrations on the original scale, in sampling date order after removing missing observations.

#### SPM helper functions

- `prepareSPM(epidemicdata, sewagedata, input = c("daily", "weekly"), method = "linear")` — Prepares positive incidence values, sampling dates, log10 concentrations, and a matrix of date differences.
- `evaluateSPM(m, sigma, data, sigma0 = 3, lambda_sigma = 0, pI = 2/3)` — Uses the output of `prepareSPM()` to compute fitted values and the objective at a given parameter pair.
- `makeObjectiveSPM(epidemicdata, sewagedata, sigma0 = 3, lambda_sigma = 0, input = c("daily", "weekly"), method = "linear")` — Returns a function of `m` and `sigma` that evaluates the objective.

## Basic example

After completing [Requirements](#requirements), prepare your own weekly `epidemicdata` (`date`, `infected`) and wastewater measurements `sewagedata` (`date`, `virus`). This example uses `"constant"` to preserve weekly totals. For daily epidemiological data, set `frequency` to `"daily"`.

```r
frequency <- "weekly"
method <- "constant"

# Check for missing weeks in weekly input
if (frequency == "weekly") {
  weeks <- preprocess_sentinel(epidemicdata)
  print(subset(weeks, imputed))
}

# Fit the shedding profile
fit <- paramEstimBySPM(
  epidemicdata, sewagedata, input = frequency, method = method
)
stopifnot(fit$convergence == 0)

# Predict daily log10 viral concentrations
virus_pred <- virus_prediction_by_SPM(
  epidemicdata, v = fit$v, m = fit$m, sigma = fit$sigma,
  input = frequency, method = method
)

# Estimate daily infection counts from wastewater measurements
infected_fit <- infected_prediction_by_SPM(
  sewagedata, est_v = fit$v, est_m = fit$m, est_sigma = fit$sigma
)
infected_pred <- infected_fit$resI
head(infected_pred)
```

## Notes

Call `set.seed()` before onset reconstruction for reproducibility. For long gaps, inspect `imputed` and assess how interpolation choices affect the estimates. The statistic `fit$R2` measures fit to the observations used for estimation. Evaluate forecasting accuracy on a separate period.

## License

[MIT License](LICENSE)
