[![MIT License](https://custom-icon-badges.herokuapp.com/badge/license-MIT-8BB80A.svg?logo=law&logoColor=white)](../LICENSE)
[![R](https://custom-icon-badges.herokuapp.com/badge/R-198CE7.svg?logo=R&logoColor=white)]()
[![COVIVIS](https://img.shields.io/badge/COVIVIS-v1-CCCCCC?link=https%3A%2F%2Fcovivis.soken.ac.jp%2F)](https://covivis.soken.ac.jp/)

# COVIVIS: Functions for Epidemiological and Wastewater Data Analysis (Version 1)

<p align="center">
  <img src="../COVIVIS_logo.png" alt="COVIVIS logo" width="640">
</p>

[Japanese README](README.md)

This guide covers [COVIVIS_R_functions_v1_20251006.R](COVIVIS_R_functions_v1_20251006.R) in this directory.

The functions reconstruct symptom onset dates from report dates and relate epidemiological data to viral concentrations in wastewater using linear regression (LM), an exponential model (EM), and a shedding profile model (SPM). The [basic example](#basic-example) shows how to estimate the number of cases with symptom onset on each sampling date from wastewater measurements.

## Requirements

Set your working directory to `COVIVIS_R_functions_v1_20251006`. Install any missing packages before running the code for the first time.

```r
# install.packages(c("dplyr", "magrittr", "nleqslv"))
library(dplyr)
library(magrittr)
library(nleqslv)
source("COVIVIS_R_functions_v1_20251006.R")
```

The packages above support onset reconstruction. If you already have parameter estimates and only need `vi.prediction_by_spm()`, run the `source()` line in a standard R session.

## Data format

Supply each time series as a two-column `data.frame` sorted by date, with one row per date. Name the first column `date` and use the R class `Date`.

| Argument | Second column | Time scale |
| --- | --- | --- |
| `reporteddata` | Reported case count (nonnegative integer) | Daily |
| `sentineldata` | Reported cases per sentinel site (fractional values allowed) | Daily |
| `onsetdata` | Cases by onset date, overall or per sentinel site | Consecutive calendar days |
| `sewagedata` | Viral concentration in wastewater on the original scale | Sampling dates |
| `xdata`, `ydata` | Positive numeric values for regression | Matched by date |

## Function reference

### 1. Reconstructing onset dates from report dates

#### `find_me_from_sd(xmean, xsd)`

Numerically solves for the Weibull shape and scale parameters from the mean and standard deviation of the reporting delay in days. Returns `c(shape, scale)`.

#### `generate_onset(reporteddata, xmu, xsd)`

Draws reporting delays from a Weibull distribution, subtracts them from report dates, and counts cases by onset date. The arguments `xmu` and `xsd` specify the mean and standard deviation of the delay in days. Returns a data frame with columns `date` and `onset`.

#### `generate_onset_sentinel(sentineldata, xmu, xsd)`

Multiplies reports per sentinel site by 100, or by 1,000 if the minimum is below 0.01. It then simulates onset dates and converts the counts back to the original units. Both reconstruction functions retain only dates present in the input and replace the final value with the preceding value. Use `set.seed()` before calling either function for reproducible results.

### 2. Linear regression and coefficients of determination

#### `param_estim_by_lm(xdata, ydata)`

Fits `log10(y) = a + b * log10(x)` using complete observations on dates common to both series. Returns a vector of 12 values in order: intercept, slope, critical t-value, sample size, mean of the log-transformed predictor, sum of squared deviations of that predictor from its mean, residual variance, `SSE`, `SSR`, `SST`, `rsq1`, and `rsq2`.

#### `epi.prediction_by_lm(xdata, pa, pb, tval, num.d, xmean, sxx, uv, rsq)`

Pass the first seven fitted values from `param_estim_by_lm()` in order as arguments `pa` through `uv`. Returns predictions and 95% confidence and prediction intervals for each date on the log10 scale. The function does not use `rsq`.

#### `Rsquared_in_lm(xdata, ydata, pa, pb)`

Evaluates the regression fit on the log10 scale for dates common to both series, using the supplied intercept and slope.

#### `Rsquared(observeddata, predicteddata)`

Supply numeric vectors of observed and predicted values of the same length and in the same order. Match dates and apply any log transformation before calling the function.

Both evaluation functions return the residual sum of squares (SSE), regression sum of squares (SSR), total sum of squares (SST), `1 - SSE/SST`, and `SSR/SST`, in that order. The last two values can differ.

### 3. Exponential model (EM)

#### `iv.param_estim_by_em(onsetdata, sewagedata)`

Models shedding as decreasing exponentially with distance from symptom onset on either side of the onset date. Minimizes the sum of squared residuals for log10 viral concentrations. Returns a list containing the shedding coefficient `v`, the pre-onset and post-onset decay rates `omega` and `gamma`, respectively, and the residual standard deviation `rsd`.

#### `iv.prediction_by_em(onsetdata, v, omega, gamma, pr)`

Estimates viral concentrations from daily onset counts. Returns `predicted.v` and interval bounds on the log10 scale. Set `pr` to the residual standard deviation.

#### `vi.prediction_by_em(sewagedata, v, omega, gamma, pr)`

Uses a shedding matrix to estimate onset counts from wastewater viral concentrations. The output columns match those of `vi.prediction_by_spm()` below.

### 4. Shedding profile model (SPM)

#### `vi.param_estim_by_spm(sewagedata, onsetdata)`

Models shedding as `v * exp(-(x - m)^2 / (2 * sigma^2))`, where `x` is the number of days relative to symptom onset. Uses L-BFGS-B to minimize the sum of squared residuals for log10 onset counts and plots the fitted shedding curve.

| Returned list elements | Description |
| --- | --- |
| `v`, `m`, `sigma` | Peak height, time from onset to peak in days, and profile width in days |
| `rsd` | Square root of the residual sum of squares divided by the number of valid sampling dates minus three, i.e., `sqrt(RSS / (n - 3))` |
| `SSE`, `SSR`, `SST`, `rsq1`, `rsq2` | Fit statistics on the log10 scale for dates when both observed and estimated onset counts are at least `0.1/7` |

Use at least four valid sampling dates within the period covered by the onset series. The initial value of `v` is the maximum concentration divided by the onset count on that date. Check that the maximum occurs on a single date and that the onset count on that date is positive.

#### `vi.prediction_by_spm(sewagedata, v, m, sigma, pr)`

Pass the three fitted parameters and set `pr = fit$rsd`. The function constructs a daily series over the sampling period, removes rows and columns of the shedding matrix corresponding to missing concentrations, and solves the resulting system of linear equations. It returns one row per sampling date with a measured concentration.

| Output column | Description |
| --- | --- |
| `date` | Sampling date |
| `sewage` | Log10 viral concentration in wastewater |
| `prediction.y` | Log10 estimated onset count |
| `ci.lw`, `ci.up` | Lower and upper confidence limits on the log10 scale |
| `pi.lw`, `pi.up` | Lower and upper prediction limits on the log10 scale |

For `n` sampling dates with measurements, the function uses half-widths of `1.96 * pr / sqrt(n)` for confidence intervals and `1.96 * pr * sqrt(1 + 1/n)` for prediction intervals.

## Basic example

Load the functions as described in [Requirements](#requirements). Prepare two data frames from your own data.

- `onsetdata` contains daily onset counts (`date`, `onset`). To reconstruct these counts from reports, use the output of `generate_onset()` or `generate_onset_sentinel()`.
- `sewagedata` contains wastewater viral concentrations (`date`, `sewage`) measured during the period covered by the onset series. Supply concentrations on their original scale.

```r
# Estimate the shedding profile parameters
fit <- vi.param_estim_by_spm(sewagedata, onsetdata)

# Estimate onset counts on sampling dates and convert back to the original scale
pred <- vi.prediction_by_spm(sewagedata, fit$v, fit$m, fit$sigma, pr = fit$rsd)
result <- data.frame(date = pred$date, onset = 10^pred$prediction.y)
head(result)
```

The units of `result$onset` match those of the input onset counts. If the input is cases per sentinel site, the estimates are also cases per sentinel site.

## Notes

- With weekly sampling, the output includes estimates only for sampling dates.
- If the linear system cannot be solved, the function returns `NA` for the estimates. During fitting, the objective function replaces nonpositive values with a small positive number. During prediction, the function takes the logarithm of the solution directly, so negative values yield `NaN` and zeros yield `-Inf`.

## License

[MIT License](../LICENSE)
