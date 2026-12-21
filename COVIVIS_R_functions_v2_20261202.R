### EpiPredFunctionsRevised20261202.R ###
## updated on 
##
## required libraries 
## library("dplyr") # for mutate 
## library("magrittr") # for %<>%
## library(nleqslv) # for nleqslv
## library(nnls) # for nnls # Added on 2026/03/31
## library(nloptr) # for nloptr # Added on 2026/11/26


# Find shape and scale parameters used in weibull distribution from mean and standard deviation of a data
find_me_from_sd <-function(xmean,xsd){
  
  g <- function(z){
  
    m=(z[1])^2  # shape parameter
    e=(z[2])^2  # scale parameter
    
    f1=e*gamma(1+(1/m))-xmean  # mean
    f2=sqrt( (e^2)*( gamma(1+(2/m)) - gamma(1+(1/m))^2 ) ) -xsd  
    
    c(f1,f2)
  } 
  
  init <- c(1,1)  # initial value
  
  gsol <- nleqslv(init, g) 
  
 
  return(c((gsol$x[1])^2, (gsol$x[2])^2)) # return(m:shape,e:scale)
  
}


# Back projection of disease onset counts from the number of reported cases using Monte Carlo method (Notifiable disease surveillance)
generate_onset <- function(reporteddata,xmu,xsd){  # xmu:mean, xsd:SD
  
  # find shape parameter m and scale parameter e from mean and SD, respectively.
  m <- find_me_from_sd(xmu,xsd)[1] # shape
  e <- find_me_from_sd(xmu,xsd)[2] # scale
  
  colnames(reporteddata) <- c("date","reported")

  rep_delay = list(shape = m, scale = e) 
  generated_onset_day_list <- list()
  
  for (d in 1:length(reporteddata$date)) {
    rep.day <-  reporteddata$date[d]
    n <-  reporteddata$reported[d]
    if (n > 0) {
      r <- rweibull(n, shape = rep_delay$shape, scale = rep_delay$scale)
      generated_onset_day_list <- c(generated_onset_day_list, rep.day-r)
    }
  }
  generated_onset_day_list <- as.Date(unlist(generated_onset_day_list))
  
  df_gen_onset <- as.data.frame(table(generated_onset_day_list))
  colnames(df_gen_onset) <- c("date", "onset")
  df_gen_onset %<>% mutate(df_gen_onset, date=as.Date(date))
  
  df_rep_ons <- merge(reporteddata, df_gen_onset, by="date", all.x=T)
  df_rep_ons [is.na(df_rep_ons)] = 0 # NA in column onset is replaced by 0
  df_rep_ons$onset <- replace(df_rep_ons$onset,nrow(df_rep_ons),df_rep_ons$onset[nrow(df_rep_ons)-1]) 
  
  
  return(df_rep_ons[,-2])
}

## Preprocessing sentinel reported data -- 2026/12/10
preprocess_sentinel <- function(sentineldata) {
  
  # Require two columns: reporting period end date and reported value.
  if (!(is.data.frame(sentineldata) || is.matrix(sentineldata)) ||
      ncol(sentineldata) != 2L || nrow(sentineldata) < 1L) {
    stop("Provide at least one row with exactly two columns.")
  }
  
  x <- as.data.frame(sentineldata)
  
  # Accept Date, POSIXt, or ISO-formatted date strings.
  parse_date <- function(v) {
    if (inherits(v, "Date")) return(v)
    if (inherits(v, "POSIXt")) return(as.Date(v))
    if (is.factor(v)) v <- as.character(v)
    
    if (!is.character(v)) {
      stop("Dates must be Date objects or YYYY-MM-DD strings.")
    }
    
    result <- suppressWarnings(as.Date(v, format = "%Y-%m-%d"))
    
    if (anyNA(result) || any(format(result, "%Y-%m-%d") != v)) {
      stop("Invalid dates: use YYYY-MM-DD format.")
    }
    
    result
  }
  
  values <- x[[2L]]
  
  if (!is.numeric(values)) {
    stop("Reported values must be numeric; use NA for missing values.")
  }
  
  if (any(is.nan(values) | is.infinite(values)) ||
      any(values < 0, na.rm = TRUE)) {
    stop("Reported values must be non-negative and finite, or NA.")
  }
  
  d <- data.frame(
    end_date = parse_date(x[[1L]]),
    reported = values
  )
  
  # Reporting period end dates must be finite, non-missing, whole-day values.
  date_numbers <- as.numeric(d$end_date)
  
  if (any(!is.finite(date_numbers)) ||
      any(date_numbers != floor(date_numbers))) {
    stop("Reporting dates must be valid whole-day values.")
  }
  
  d <- d[order(d$end_date), , drop = FALSE]
  
  # Reject duplicate reporting period end dates.
  if (anyDuplicated(d$end_date)) {
    stop("Duplicate reporting period end dates.")
  }
  
  # Period end dates must be separated by multiples of seven days.
  if (nrow(d) > 1L) {
    intervals <- as.numeric(diff(d$end_date))
    
    if (any(intervals %% 7 != 0)) {
      stop("Reporting period end dates must be separated by multiples of seven days.")
    }
  }
  
  # Build a complete weekly series within the supplied date range.
  end_dates <- seq(
    min(d$end_date),
    max(d$end_date),
    by = "7 days"
  )
  
  index <- match(end_dates, d$end_date)
  
  # Each value covers the seven days ending on the period end date.
  result <- data.frame(
    start_date = end_dates - 6,
    end_date   = end_dates,
    reported   = d$reported[index]
  )
  
  # Flag values requiring imputation:
  # TRUE for added missing weeks or existing rows with NA reports;
  # FALSE for observed reports, including zero.
  result$imputed <- is.na(result$reported)
  
  # Interpolate missing values using reporting period end dates.
  if (any(result$imputed)) {
    known <- !result$imputed
    
    # Require observations on both sides; do not extrapolate.
    if (!known[1L] || !known[nrow(result)]) {
      stop("The first and last reporting periods must have observed values.")
    }
    
    result$reported[result$imputed] <- approx(
      x      = as.numeric(result$end_date[known]),
      y      = result$reported[known],
      xout   = as.numeric(result$end_date[result$imputed]),
      method = "linear",
      rule   = 1
    )$y
  }
  
  result
} ## end of preprocess_sentinel()


# Generation of back-projected disease onset counts from sentinel data -- 2026/12/03
generate_onset_sentinel <- function(
    sentineldata, xmu, xsd,
    output = c("daily", "weekly", "both")
) {
  # sentineldata requires two columns in this order:
  # reporting period end date and reports per sentinel.
  
  output <- match.arg(output)

  # Validate reporting periods and fill missing weekly reports.
  prepared <- preprocess_sentinel(sentineldata)
  
  # Distribute each weekly report evenly over its seven-day period.
  daily_dates <- seq(
    min(prepared$start_date),
    max(prepared$end_date),
    by = "day"
  )
  
  daily_reports <- rep(prepared$reported / 7, each = 7L)
  
  # Find Weibull shape and scale parameters from mean and SD.
  parameters <- find_me_from_sd(xmu, xsd)
  m <- parameters[1L]  # shape
  e <- parameters[2L]  # scale
  
  # Apply the original scaling rule to the daily reported values.
  if (100 * min(daily_reports) < 1.0) {
    ord <- 1000
  } else {
    ord <- 100
  }
  
  reporteddata <- data.frame(
    date = daily_dates,
    reported = ord * daily_reports
  )
  
  # Generate onset dates by subtracting Weibull delays from report dates.
  generated_onset_day_list <- list()
  
  for (d in seq_len(nrow(reporteddata))) {
    rep.day <- reporteddata$date[d]
    n <- reporteddata$reported[d]
    
    if (n > 0) {
      r <- rweibull(
        n,
        shape = m,
        scale = e
      )
      
      generated_onset_day_list <- c(
        generated_onset_day_list,
        rep.day - r
      )
    }
  }
  
  generated_onset_days <- as.Date(
    unlist(generated_onset_day_list),
    origin = "1970-01-01"
  )
  
  # Aggregate generated onset dates and restore the original scale.
  if (length(generated_onset_days) > 0L) {
    df_gen_onset <- as.data.frame(table(generated_onset_days))
    colnames(df_gen_onset) <- c("date", "onset")
    
    df_gen_onset$date <- as.Date(as.character(df_gen_onset$date))
    df_gen_onset$onset <- df_gen_onset$onset / ord
    
  } else {
    # Allow an empty simulation to produce a complete zero-valued series.
    df_gen_onset <- data.frame(
      date = as.Date(character()),
      onset = numeric()
    )
  }
  
  # ==========================================================
  # Output preparation
  # ==========================================================
  
  # Retain the supplied reporting range.
  daily <- merge(
    data.frame(date = daily_dates),
    df_gen_onset,
    by = "date",
    all.x = TRUE,
    sort = TRUE
  )
  
  # Dates with no generated onset counts are assigned zero.
  daily$onset[is.na(daily$onset)] <- 0
  
  # Preserve the original endpoint adjustment.
  last_row <- nrow(daily)
  
  if (last_row >= 2L) {
    daily$onset[last_row] <- daily$onset[last_row - 1L]
  }
  
  # Aggregate daily onset values over the completed weekly periods.
  weekly <- data.frame(
    date = prepared$end_date,
    onset = vapply(seq_len(nrow(prepared)), function(i) {
      sum(daily$onset[
        daily$date >= prepared$start_date[i] &
          daily$date <= prepared$end_date[i]
      ])
    }, numeric(1))
  )
  
  switch(
    output,
    daily = daily,
    weekly = weekly,
    both = list(daily = daily, weekly = weekly)
  )
} ## end of generate_onset_sentinel()




# Calculate confidence interval (CI) and prediction interval (PI) widths
# from time-series residuals -- 2026/03/31
calc_ts_CI <- function(obs, pred, n_param = 3, conf_level = 0.95) {
  # 1. Calculate residuals (assuming the log scale).
  res <- obs - pred
  n <- length(res)
  
  # 2. Calculate the unbiased variance Ve (degrees of freedom: n - n_param).
  ve <- sum(res^2) / (n - n_param)
  
  # 3. Calculate the effective sample size n_eff using lag-1 autocorrelation rho1.
  rho1 <- acf(res, plot = FALSE)$acf[2]
  n_eff <- n * (1 - rho1) / (1 + rho1)
  
  # 4. Set the effective degrees of freedom (df_eff).
  # Subtract the number of parameters from the effective sample size.
  df_eff <- n_eff - n_param
  
  # Keep degrees of freedom at or above one to prevent calculation errors.
  if (df_eff < 1) df_eff <- 1
  
  # 5. Obtain the t-distribution quantile (t-score).
  t_score <- qt(1 - (1 - conf_level) / 2, df = df_eff)
  
  # # 6. Calculate confidence interval (CI) and prediction interval (PI) widths using the effective sample size.
  # ci_width <- t_score * sqrt(ve / n_eff)
  # pi_width <- t_score * sqrt( ve*(1+1/n_eff) ) 
  # # pi_width <- 1.96 * sqrt(ve) # For large sample sizes
  
  # 6. Calculate confidence interval (CI) and prediction interval (PI) widths using the original sample size.
  ci_width <- t_score * sqrt(ve / n) # 1.96 * sqrt(ve / n)
  pi_width <- t_score * sqrt( ve*(1+1/n) ) # 1.96 * sqrt(ve)
  # pi_width <- 1.96 * sqrt(ve) # For large sample sizes
  
  # Return the results as a list.
  return(list(
    ve = ve,
    n_eff = n_eff,
    rho1 = rho1,
    ci_width = ci_width,
    pi_width = pi_width,
    summary = paste0("元のn: ", n, " / 有効標本サイズ n_eff: ", round(n_eff, 2))
  ))
} # end of function 



# Create a data frame for prediction plots with CI and PI -- 2026/03/24.
plot_result_cipi <- function(dataframe, ci,pi){ # dataframe("date","predicted",ci,pi)
  
  # Ensure interval widths match the scale of the predicted values (log or original).
  
  date<- dataframe[,1]
  predicted <- dataframe[,2]
  
  ## For the log scale ##
  log_df <-  data.frame(date=date, predicted.log=predicted, CI_lower=predicted-ci, CI_upper=predicted+ci, PI_lower=predicted-pi, PI_upper=predicted+pi)
  
  return( log_df )
  
}# end of function

# Create a data frame for prediction plots with CI and PI on the original scale -- added on 2026/03/24; input is on the log scale.
plot_result_cipi_nonlog <- function(dataframe, ci,pi){ # dataframe("date","predicted",ci,pi)
  
  # Ensure interval widths match the scale of the predicted values (log or original).
  
  date<- dataframe[,1]
  predicted <- dataframe[,2]
  
    ## For the original scale ##
  df <-  data.frame(date=date, predicted=10^predicted, CI_lower=10^predicted * 10^(-ci), CI_upper=10^predicted * 10^(+ci), PI_lower=10^predicted * 10^(-pi), PI_upper=10^predicted * 10^(+pi))

  return( df )
  
}# end of function


# Aggregate predicted daily infection counts into periods ending on observation dates -- added on 2026/03/24.
weekly_prediction <- function(weeklyobserved,dailypredicted){ 
  
  # predI_df: data.frame(date, predicted), daily predictions # predI.period1
  predI_df <- data.frame(date=dailypredicted$date, predicted=dailypredicted$estimated_cases)
  # predI_aligned_df: data.frame(date), weekly observation dates # teitendata
  predI_aligned_df <- data.frame(date=weeklyobserved$date) 
  
  # Ensure dates have the Date class.
  predI_df$date <- as.Date(predI_df$date)
  predI_aligned_df$date  <- as.Date(predI_aligned_df$date)
  
  # Aggregate values.
  predI_aligned_df$pred_sum <- sapply(predI_aligned_df$date, function(d) {
    sum(
      predI_df$pred[
        predI_df$date >= (d - 6) & predI_df$date <= d
      ],
      na.rm = TRUE
    )
  })
  
  return(predI_aligned_df)
  
} # end of function


# R-squared in a simple linear regression model
Rsquared_in_lm<- function(xdata,ydata,pa,pb){
  
  xy.data <- merge(xdata, ydata, by=1)
  xy.data <- na.omit(xy.data)
  
  nn <- nrow(xy.data)
  
  colnames(xy.data) <- c("date","x","y")
  
  edat.log <- data.frame(lx=log10(xy.data$x), ly=log10(xy.data$y))
  
  
  lx <- log10(xdata[,2])
  
  # predicted y ... this prediction needs regression parameters estimated from other data.
  pre.y <- pa + pb*edat.log$lx
  
  
  ### R-squared ###
  
  # observed y
  obs.y <- edat.log$ly
  
  # mean y
  ymean <- mean(obs.y) # mean of y
  
  # sum of squared error = residual sum of squares
  SSE <- sum ( ( obs.y - pre.y )^2 )
  
  #  regression sum of squares
  SSR <- sum ( ( pre.y - ymean)^2 )
  
  # total sum of squared
  SST <- sum( (obs.y - ymean)^2 )
  
  # R-squared.1
  rsq1 <-   1-(SSE/SST)
  
  # R-squared.2
  rsq2 <-   SSR/SST
  
  
  # adjusted R-squared 
  #adj.rsq <- 1-(SSE/SST)*( (nn-1)/(nn-2) )
  
  #return( c(rsq1,rsq2) )
  return( c(SSE,SSR,SST,rsq1,rsq2) )
  
}


Rsquared <- function(observeddata, predicteddata){
  
  # The number of data (sample size)
  # nn <- length(observeddata)
  
  if(length(observeddata) != length(predicteddata))
    stop("length mismatch")
  
  # mean of observed onset data  
  meano <-  mean( observeddata )
  
  # sse: sum of squared errors = rss
  #sse <- rss
  sse <- sum( ( observeddata - predicteddata )^2 ) 
  
  # ssr: sum of squares of predicted values around mean (valid as SSR only for OLS with intercept)
  ssr <- sum( (predicteddata - meano)^2 )
  
  # sst: sum of squares total
  sst <- sum( (observeddata - meano)^2 )
  
  if(sst == 0)
    stop("SST is zero: R-squared undefined")
  
  # R-squared.1
  rsq1 <- 1-(sse/sst)
  
  # adjusted R-squared.1 
  #adj.rsq1 <- 1-(sse/sst)*( (nn-1)/(nn-2) )
  
  # R-squared.2
  rsq2 <- ssr/sst
  
  #return(c(rsq1,adj.rsq1,rsq2,sse,ssr,sst))
  return(c(sse,ssr,sst,rsq1,rsq2))
  
  
} # end of function


### Helper functions supporting paramEstimBySPM() 
### Created by AS on 2026/11/26
#
# ============================================================
# 1. Data preprocessing
# ============================================================
#
#*** dayNumber()
#
# Convert dates to numeric values representing days since 1970-01-01. 
dayNumber <- function(d) {
  if (is.numeric(d)) return(as.numeric(d))
  as.numeric(as.Date(d))
}

# *** dailyData() ##### revised on 2026/11/19 #####
#
# Convert aggregated epidemic reports to daily incidence.
# If the median reporting interval exceeds 3 days:
# 1. Divide each reported count by its reporting interval.
# 2. Assign the daily average to the midpoint of that interval.
# 3. Generate daily incidence using linear or constant interpolation.
#
# method = "linear"   : Linear interpolation between interval midpoints.
# method = "constant" : Uniform allocation within each reporting interval.

dailyData <- function(data, method = "linear") {
  
  #method <- match.arg(method, c("linear", "constant"))
  method <- match.arg(method, c("linear", "constant", "linear_report"))
  
  d <- data.frame(
    day   = dayNumber(data[, 1]),
    value = as.numeric(data[, 2])
  )
  
  # Remove non-finite values and sort by date.
  d <- d[is.finite(d$day) & is.finite(d$value), ]
  d <- d[order(d$day), , drop = FALSE]
  
  if (nrow(d) < 2) stop("Insufficient epidemic data.")
  
  # Check for duplicate dates before returning the original data.
  if (anyDuplicated(d$day)) {
    stop("Duplicate dates in epidemic data.")
  }
  
  # Calculate reporting intervals.
  intervals <- diff(d$day)
  
  # Use the original data if the median interval is 3 days or less.
  if (median(intervals) <= 3) return(d)
  
  
  # The first report has no known starting date.
  # Exclude it from interpolation.
  reportDays <- d$day[-1]
  startDays  <- d$day[-nrow(d)]
  
  # Calculate the midpoints of reporting intervals:
  # tau_i = (t_{i-1} + t_i) / 2
  midDays <- (startDays + reportDays) / 2
  
  # Calculate average daily incidence:
  # J_i = I_i / (t_i - t_{i-1})
  dailyAverage <- d$value[-1] / intervals
  
  # Generate daily dates within the covered reporting periods.
  newDays <- seq(
    min(startDays) + 1,
    max(reportDays),
    by = 1
  )
  
  if (method == "constant") {
    
    # Assign each interval's daily average to (start day, report day].
    index <- findInterval(newDays - 1, d$day)
    newValues <- dailyAverage[index]
    
  } else if (length(dailyAverage) == 1L) {
    
    # With only one reporting interval, use a constant daily average.
    newValues <- rep(dailyAverage, length(newDays))
    
  } else {
    
    # Place daily averages at interval midpoints or report days.
    anchorDays <- if (method == "linear") midDays else reportDays
    
    # Interpolate linearly; use the nearest endpoint value outside the range.
    newValues <- approx(
      x      = anchorDays,
      y      = dailyAverage,
      xout   = newDays,
      method = "linear",
      rule   = 2
    )$y
  }
  
  data.frame(day = newDays, value = newValues)
} ## end of dailydata()


dailyDataWeekly <- function(
    data,
    method = "linear",
    input = c("daily", "weekly")
) {
  
  # Input requires two columns: date and value.
  # For weekly input, date is the end of a seven-day reporting period.
  method <- match.arg(
    method,
    c("linear", "constant", "linear_report")
  )
  input <- match.arg(input)
  
  if (!(is.data.frame(data) || is.matrix(data)) ||
      ncol(data) != 2L || nrow(data) < 1L) {
    stop("Provide at least one row with exactly two columns.")
  }
  
  data <- as.data.frame(data)
  
  # Convert dates to day numbers and values to numeric.
  values <- data[[2L]]
  if (is.factor(values)) values <- as.character(values)
  
  d <- data.frame(
    day   = dayNumber(data[[1L]]),
    value = as.numeric(values)
  )
  
  if (input == "daily") {
    
    # Preserve the original handling of daily input.
    # Remove non-finite values and sort by date.
    d <- d[
      is.finite(d$day) & is.finite(d$value),
      ,
      drop = FALSE
    ]
    d <- d[order(d$day), , drop = FALSE]
    
    if (nrow(d) < 2L) {
      stop("Insufficient epidemic data.")
    }
    
    if (anyDuplicated(d$day)) {
      stop("Duplicate dates in epidemic data.")
    }
    
    # Return daily values without interpolation or division.
    return(d)
  }
  
  # Weekly reporting period end dates must be valid whole-day values.
  if (any(!is.finite(d$day)) ||
      any(d$day != floor(d$day))) {
    stop("Weekly reporting dates must be valid whole-day values.")
  }
  
  # Recover calendar dates from day numbers.
  # Use dayNumber() to identify its date origin.
  origin_day <- dayNumber(as.Date("1970-01-01"))
  
  report_dates <- as.Date(
    d$day - origin_day,
    origin = "1970-01-01"
  )
  
  # Construct seven-day reporting periods.
  # weekly_input <- data.frame(
  #   start_date = report_dates - 6,
  #   end_date   = report_dates,
  #   reported   = d$value
  # )
  weekly_input <- data.frame(
    end_date = report_dates,
    reported = d$value
  )
  
  # Validate weekly periods and fill missing weekly reports.
  prepared <- preprocess_sentinel(weekly_input)
  
  # Include every reporting period, including the first.
  startDays  <- dayNumber(prepared$start_date)
  reportDays <- dayNumber(prepared$end_date)
  
  # Calculate daily averages from completed weekly totals.
  dailyAverage <- prepared$reported / 7
  
  # Generate daily dates over the full reporting range.
  newDays <- seq(
    min(startDays),
    max(reportDays),
    by = 1
  )
  
  if (method == "constant") {
    
    # Assign each weekly average to all seven days of its period.
    newValues <- rep(dailyAverage, each = 7L)
    
  } else if (length(dailyAverage) == 1L) {
    
    # With only one reporting period, use a constant daily average.
    newValues <- rep(dailyAverage, length(newDays))
    
  } else {
    
    # Preserve the original midpoint convention:
    # each period is (start day - 1, report day].
    midDays <- ((startDays - 1) + reportDays) / 2
    
    # Place daily averages at interval midpoints or report days.
    anchorDays <- if (method == "linear") {
      midDays
    } else {
      reportDays
    }
    
    # Interpolate linearly; use endpoint values outside the range.
    newValues <- approx(
      x      = anchorDays,
      y      = dailyAverage,
      xout   = newDays,
      method = "linear",
      rule   = 2
    )$y
  }
  
  data.frame(
    day   = newDays,
    value = newValues
  )
  
} ## end of dailyDataWeekly()




# *** cleanData()
#
# Remove rows with non-finite values (NA, NaN, or \pm Inf)
# and sort the remaining rows by date.
cleanData <- function(data) {
  
  d <- data.frame(
    day   = dayNumber (data[, 1]),
    value = as.numeric(data[, 2])
  )
  
  # Remove rows where either day or value is non-finite.   
  d <- d[is.finite(d$day) & is.finite(d$value), ]
  
  # Sort rows by date. 
  # Preserve the data frame structure (drop = FALSE).
  d[order(d$day), , drop = FALSE]
}


# ============================================================
# 2. Common data preparation
# ============================================================

# *** prepareSPM()  
# SPM: Shedding Profile Model
#
# Prepare incidence and wastewater data for parameter estimation.
# Match wastewater dates with incidence dates, retain
# positive incidence values, and construct the time-difference matrix
prepareSPM <- function(
    epidemicdata, sewagedata,
    input = c("daily", "weekly"),
    method = "linear"
){
  input <- match.arg(input)
  
  # Prepare daily incidence values according to the specified input type.
  # For weekly input, validate and complete reporting periods,
  # then convert weekly totals using the selected method.
  epi <- dailyDataWeekly(
    epidemicdata,
    input = input,
    method = method
  )
  
  sewage <- cleanData(sewagedata)
  
  dates    <- epi$day
  infected <- epi$value
  
  # Retain wastewater observations on dates covered by the incidence data.
  obs <- sewage[sewage$day %in% dates, , drop = FALSE]
  
  obsDates <- obs$day
  yobs     <- obs$value
  
  # Stop if there are no observations. 
  if (length(yobs) == 0) {
    stop("No sewage observations available.")
  }
  
  # Stop if any concentration is zero or negative.
  if (any(yobs <= 0)) {
    stop("Sewage observations contain zero or negative concentrations.")
  }
  
  # Log-10 transformed observed wastewater concentrations.
  logObs <- log10(yobs)
  
  # Retain only positive incidence values (I_j > 0)
  pos <- which(infected > 0)
  
  if (length(pos) == 0) {
    stop("No positive incidence data.")
  }
  
  infectedPos <- infected[pos]
  
  # Construct the time-difference matrix:
  # xmat_ij = t_i - t_j
  # Rows (i): wastewater observation dates
  # Columns (j): incidence dates with I_j > 0
  xmat <- outer(obsDates, dates[pos], "-")
  
  # Return the data required for parameter estimation
  list(
    xmat = xmat,
    infectedPos = infectedPos,
    logObs = logObs,
    obsDates = obsDates
  )
}


# ============================================================
# 3. Common objective evaluation
# ============================================================

# *** evaluateSPM()
#
# Evaluate the viral shedding model for given values of m and sigma.
# Calculate the optimal a = log10(v) analytically, then compute
# the sum of squared errors (SSE) on the log10 scale.
# Add an optional quadratic penalty lambda_sigma * (sigma - sigma0)^2.
# Return NULL if the parameters are invalid or the predicted
# wastewater concentrations are non-positive or non-finite.

evaluateSPM <- function(
    m, sigma, data,
    sigma0 = 3,
    lambda_sigma = 0,
    pI = 2 / 3
) {
  
  if (!is.finite(m) || !is.finite(sigma) ||
      sigma <= 0.5) {
    return(NULL)
  }
  
  # Construct the Gaussian shedding kernel:
  # G_ij = exp[-(t_i - t_j - m)^2 / (2 sigma^2)]
  G <- exp(-(data$xmat - m)^2 / (2 * sigma^2))
  
  # Calculate the predicted concentrations with v = 1:
  # H_i = (1/pI) sum_j G_ij I_j
  H <- as.vector(G %*% data$infectedPos) / pI
  
  if (any(!is.finite(H)) || any(H <= 0)) {
    return(NULL)
  }
  
  # Convert predicted concentrations to the log10 scale.
  logH <- log10(H)
  
  # Calculate the optimal a = log10(v) analytically:
  # aHat = mean_i [logObs_i - logH_i]
  aHat <- mean(data$logObs - logH)
  
  # Calculate predicted log10 concentrations:
  # logPred_i = aHat + logH_i
  logPred <- aHat + logH
  
  # Calculate the sum of squared errors on the log10 scale:
  # SSE = sum_i (logPred_i - logObs_i)^2
  SSE <- sum((logPred - data$logObs)^2)
  
  # Calculate the quadratic regularization penalty:
  # penalty = lambda_sigma * (sigma - sigma0)^2
  penalty <- lambda_sigma * (sigma - sigma0)^2
  
  # Calculate the total objective function:
  # objective = SSE + penalty
  objective <- SSE + penalty
  
  # Return the parameters, fitting error, penalty, and predictions.
  list(
    a = aHat,
    v = 10^aHat,
    m = m,
    sigma = sigma,
    SSE = SSE,
    Penalty = penalty,
    Objective = objective,
    PredictedLogV = logPred
  )
}


# ============================================================
# 4. Parameter estimation
# ============================================================

# *** paramEstimBySPM()
#
# Estimate the parameters (v, m, sigma) of the viral shedding profile
# by minimizing the sum of squared errors on the log10 scale,
# with an optimal quadratic penality lambda_sigma * (sigma - sigma0)^2.
# The optimal value of a = log10(v) is calculated analytically,
# so numeric optimization is performed only over m and sigma.
# The search is restricted to sigma > 0.5.

paramEstimBySPM <- function(
    epidemicdata, sewagedata,
    sigma0 = 3, # Default value of the empirically estimated sigma (reference verification required)
    lambda_sigma = 0,
    mRange = c(-10, 30),
    sigmaRange = c(0.5001, 100),
    initial = c(m = 3, sigma = 3),
    input = c("daily", "weekly"),
    method = "linear"
) {
  
  # Check that sigma > 0.5 and lambda_sigma >= 0.
  # lambda_sigma = 0 corresponds to estimation without regularization.
  if (length(sigma0) != 1 || !is.finite(sigma0) ||
      sigma0 <= 0.5 ||
      length(lambda_sigma) != 1 ||
      !is.finite(lambda_sigma) || lambda_sigma < 0) {
    stop("Invalid sigma0 or lambda_sigma.")
  }
  
  # Check parameter bounds and initial values.
  # The initial values must lie within the specified search ranges.
  if (length(mRange) != 2 ||
      length(sigmaRange) != 2 ||
      any(!is.finite(c(mRange, sigmaRange))) ||
      mRange[1] >= mRange[2] ||
      sigmaRange[1] <= 0.5 ||
      sigmaRange[1] >= sigmaRange[2] ||
      length(initial) != 2 ||
      any(!is.finite(initial)) ||
      any(initial < c(mRange[1], sigmaRange[1])) ||
      any(initial > c(mRange[2], sigmaRange[2]))) {
    stop("Invalid parameter bounds or initial values.")
  }
  
  # Prepare incidence and wastewater data for parameter estimation.
  input <- match.arg(input)
  
  data <- prepareSPM(
    epidemicdata,
    sewagedata,
    input = input,
    method = method
  )
  
  # Define the objective function for numerical optimization.
  # par[1] = m, par[2] = sigma.
  # The objective is SSE + lambda_sigma * (sigma - sigma0)^2.
  objective <- function(par) {
    
    result <- evaluateSPM(
      m = par[1],
      sigma = par[2],
      data = data,
      sigma0 = sigma0,
      lambda_sigma = lambda_sigma
    )
    
    # Assign a large objective value if evaluation fails.
    if (is.null(result)) return(1e100)
    
    result$Objective
  }
  
  # Fing the optimal m and sigma using bounded optimization.
  fit <- optim(
    par = initial,
    fn = objective,
    method = "L-BFGS-B",
    lower = c(mRange[1], sigmaRange[1]),
    upper = c(mRange[2], sigmaRange[2])
  )
  
  # Evaluate the model at the estimated parameter values.
  result <- evaluateSPM(
    m = fit$par[1],
    sigma = fit$par[2],
    data = data,
    sigma0 = sigma0,
    lambda_sigma = lambda_sigma
  )
  
  if (is.null(result)) {
    stop("Optimization failed to find a valid solution.")
  }
  
  # Calculate R^2 on the log10 scalem excluding penalty term.
  # SST = sum_i (Y_i - mean(Y))^2, where Y_i = log10(V_i).
  # R^2 = 1 - SSE/SST.
  SST <- sum((data$logObs - mean(data$logObs))^2)
  
  R2 <- if (SST > 0) {
    1 - result$SSE / SST
  } else {
    NA_real_
  }
  
  # Return the estimated paramters, goodness of fit,
  # regularization settings, observed and predicted values,
  # and optimization convergence code.
  c(
    result,
    list(
      R2 = R2,
      sigma0 = sigma0,
      lambda_sigma = lambda_sigma,
      ObservedDates = as.Date(
        data$obsDates, origin = "1970-01-01"
      ),
      ObservedLogV = data$logObs,
      convergence = fit$convergence
    )
  )
}


# ============================================================
# 5. Objective function generator
# ============================================================
#
# This function is not used in COVIVIS.
#
# *** makeObjectiveSPM()
#
# Construct the objective function S(m, sigma) for the viral shedding model.
# The function includes the sum of squared errors (SSE) on the log10 scale
# and an optional quadratic penalty lambda_sigma * (sigma - sigma0)^2.
# Return a function of m and sigma that can be used for
# contour plotting or numerical optimization.

makeObjectiveSPM <- function(
    epidemicdata, sewagedata,
    sigma0 = 3,
    lambda_sigma = 0,
    input = c("daily", "weekly"),
    method = "linear"
) {
  
  # Check that sigma0 > 0.5 and lambda_sigma >= 0.
  # lambda_sigma = 0 corresponds to estimation without regularization.
  if (length(sigma0) != 1 || !is.finite(sigma0) ||
      sigma0 <= 0.5 ||
      length(lambda_sigma) != 1 ||
      !is.finite(lambda_sigma) || lambda_sigma < 0) {
    stop("Invalid sigma0 or lambda_sigma.")
  }
  
  # Prepare incidence and wastewater data.
  input <- match.arg(input)
  
  data <- prepareSPM(
    epidemicdata,
    sewagedata,
    input = input,
    method = method
  )
  
  # Return the objective function S(m, sigma)
  # S(m, sigma) = SSE(m, sigma) + lambda_sigma * (sigma - sigma0)^2
  function(m, sigma) {
    
    # Evaluate the model for the specified m and sigma.
    result <- evaluateSPM(
      m = m,
      sigma = sigma,
      data = data,
      sigma0 = sigma0,
      lambda_sigma = lambda_sigma
    )
    
    # Return Inf if the model evaluation fails.
    if (is.null(result)) return(Inf)
    
    # Return the total objective value, including the penalty.
    result$Objective
  }
}


############# Epidemiological model: infection count prediction #############
# V->I: prediction of the number of infected cases by Shedding Profile Model (Backward Prediction)
# Updated on 2026/11/26
# Changed virus concentrations and daily infection counts from natural logarithms to base-10 logarithms.
infected_prediction_by_SPM <- function(
    sewagedata, est_v, est_m, est_sigma, lambda = 10^2
) {
  
  # Preprocessing data
  sewagedata <- na.omit(sewagedata)
  sewagedata <- sewagedata[order(sewagedata$date), ]
  offset_days <- floor(est_m)
  start_date <- min(sewagedata$date) - offset_days
  end_date <- max(sewagedata$date)
  rep_dates <- seq(start_date, end_date, by = "day")
  tV <- as.numeric(sewagedata$date - start_date)
  tR <- as.numeric(rep_dates - start_date)
  NV <- length(tV) # length of virus data
  NR <- length(tR) # length of daily infection series
  
  # Fraction of symptomatic infections
  pI <- 2 / 3
  
  # Matrix G: Gaussian shedding profile (unchanged)
  G <- matrix(0, nrow = NV, ncol = NR)
  for (i in 1:NV) {
    diff_t <- tV[i] - tR
    z <- (diff_t - est_m) / est_sigma
    val <- est_v * exp(-(z^2 / 2))
    val[abs(z) > 10] <- 0
    G[i, ] <- val
  }
  
  if (NR < 3) {
    stop("At least three time points are required.")
  }
  
  # Second-difference matrix: (NR - 2) x NR
  D2 <- matrix(0, NR - 2, NR)
  for (i in 1:(NR - 2)) {
    D2[i, i]     <-  1
    D2[i, i + 1] <- -2
    D2[i, i + 2] <-  1
  }
  
  # Observed virus concentrations on the log10 scale
  eps <- 1e-8
  V <- log10(sewagedata$virus + eps)
  
  # Objective function
  # X = log10(x): daily infection counts on the log10 scale
  obj_fun <- function(X, G, V, D2, lambda) {
    
    x <- 10^X # Infection counts on the original scale
    
    # Predicted log10 virus concentrations
    eps_hat <- 1e-12
    V_hat <- as.numeric(log10(G %*% x + eps_hat))
    
    # Sum of squared residuals on the log10 scale
    loss <- sum((V - V_hat)^2)
    
    # Smoothness penalty for X = log10(x)
    penalty <- 0.5 * lambda * sum((D2 %*% X)^2)
    
    return(loss + penalty)
  }
  
  # Gradient with respect to X = log10(x)
  grad_fun <- function(X, G, V, D2, lambda) {
    
    x <- 10^X
    virus_hat <- as.numeric(G %*% x)
    
    eps_hat <- 1e-12
    V_hat <- as.numeric(log10(virus_hat + eps_hat))
    
    diff <- V_hat - V
    
    # The ln(10) factors from 10^X and log10() cancel.
    grad_loss <- x * colSums(
      G * (2 * diff / (virus_hat + eps_hat))
    )
    
    grad_penalty <- lambda * as.numeric(
      t(D2) %*% (D2 %*% X)
    )
    
    return(grad_loss + grad_penalty)
  }
  
  x_init <- rep(0.1, NR)
  X_init <- log10(x_init)
  
  # Optimization
  res <- nloptr(
    x0 = X_init,
    eval_f = obj_fun,
    eval_grad_f = grad_fun,
    # x_i = 10^X_i > 0; no lower bound is necessary.
    opts = list(
      "algorithm" = "NLOPT_LD_LBFGS",
      "xtol_rel" = 1.0e-6,
      "maxeval" = 5000
    ),
    G = G, V = V, D2 = D2, lambda = lambda
  )
  
  # Restore infection counts from the optimized log10 values
  est_X <- res$solution
  estimated_x <- 10^est_X
  
  return(
    list(
      resI = data.frame(
        date = rep_dates,
        estimated_cases = estimated_x * pI # Infection counts multiplied by the symptomatic fraction
      ),
      resV = as.numeric(G %*% estimated_x)
    )
  )
}


# ### This function is not used in COVIVIS ### 
# I->V: prediction of virus concentration by Shedding Profile Model (Forward Prediction)
# Predict wastewater virus concentrations using the shedding profile model.
virus_prediction_by_SPM <- function(
    epidemicdata, v, m, sigma,
    input = c("daily", "weekly"),
    method = "linear"
) {
  
  # Input requires two columns: date and incidence value.
  # For weekly input, date represents the reporting period end date.
  input <- match.arg(input)
  
  # Validate model parameters.
  if (length(v) != 1L || !is.finite(v) || v <= 0 ||
      length(m) != 1L || !is.finite(m) ||
      length(sigma) != 1L || !is.finite(sigma) || sigma <= 0.5) {
    stop("Require finite parameters: v > 0, m, and sigma > 0.5.")
  }
  
  # Prepare daily incidence values using the selected input type and method.
  epi <- dailyDataWeekly(
    epidemicdata,
    input = input,
    method = method
  )
  
  dates <- epi$day
  infected <- epi$value
  
  if (any(!is.finite(infected)) || any(infected < 0)) {
    stop("Incidence values must be finite and non-negative.")
  }
  
  # Fraction of symptomatic infections, consistent with evaluateSPM().
  pI <- 2 / 3
  
  # Construct the actual time-difference matrix.
  # Rows: prediction dates; columns: incidence dates.
  # xmat_ij = t_i - t_j.
  xmat <- outer(dates, dates, "-")
  
  # Construct the Gaussian shedding kernel.
  G <- exp(
    -(xmat - m)^2 / (2 * sigma^2)
  )
  
  # Predict concentrations on the original scale.
  # V_i = (v / pI) * sum_j G_ij * I_j.
  predicted <- as.vector(G %*% infected) * (v / pI)
  
  if (any(!is.finite(predicted))) {
    stop("Predicted concentrations contain non-finite values.")
  }
  
  # Preserve the original lower bound before log10 transformation.
  predicted <- pmax(predicted, 1e-6)
  
  # Return dates and log10-transformed predicted concentrations.
  origin_day <- dayNumber(as.Date("1970-01-01"))
  
  data.frame(
    date = as.Date(
      dates - origin_day,
      origin = "1970-01-01"
    ),
    pred.virus = log10(predicted)
  )
  
} ## end of virus_prediction_by_SPM()




############# Linear model: parameter estimation #############
# parameter estimation by linear regression model: updated on 2025/08/19
param_estim_by_LM <- function(xdata,ydata){
  
  
  xy.data <- merge(xdata, ydata, by=1) 
  xy.data <- na.omit(xy.data)
  
  colnames(xy.data) <- c("date","x","y")
  
  edat.log <- data.frame(lx=log10(xy.data$x), ly=log10(xy.data$y)) 
  tr.lm <- lm(edat.log$ly ~ edat.log$lx, data=edat.log)
  
  tr.a <- as.numeric(coef(tr.lm)[1]) # intercept
  tr.b <- as.numeric(coef(tr.lm)[2]) # slope
  
  est_value <- function(x){ 
    a <- tr.a # intercept
    b <- tr.b # slope
    
    y <- a + b*x
    return(y)
  }
  
  pre.y <- unlist( lapply(edat.log$lx,est_value) )
  obs.y <- edat.log$ly
  
  
  num.d <- length(pre.y) # the number of data
  if(num.d>=3){nn<-num.d}else{nn<-3} # degree of freedom > 0
  
  # t-distribution
  tval <- qt(0.025, nn-2 ,lower.tail = FALSE ) # t(N-2,alpha=0.025)
  
  obs.x <- edat.log$lx # observed x
  xmean <- mean(obs.x) # mean of x
  
  sxx <- sum( (obs.x - xmean)^2 )
  
  # residual sum of squares
  rss <- sum( (obs.y - pre.y)^2 )
  
  # unbiased variance
  uv <-  rss/(nn-2)
  
  ### R-squared ### 
  # mean y
  ymean <- mean(obs.y) # mean of y
  
  # sum of squared error = residual sum of squares
  SSE <- rss 
  
  #  regression sum of squares 
  SSR <- sum ( ( pre.y - ymean)^2 )
  
  # total sum of squared
  SST <- sum( (obs.y - ymean)^2 )
  
  # R squared.1
  rsq1 <-   1-(SSE/SST) 
  
  # R squared.2
  rsq2 <-   SSR/SST 
  
  # adjusted R-squared 
  # adj.rsq <- 1-(SSE/SST)*( (nn-1)/(nn-2) )

  
  #return(c(tr.a,tr.b,tval,num.d,xmean,sxx,uv,rsq1,rsq2))
  return(c(tr.a,tr.b,tval,num.d,xmean,sxx,uv,SSE,SSR,SST,rsq1,rsq2))
  
} # end of function


############# Linear model: prediction #############
# prediction of disease onset counts by linear regression model: updated on 2024/10/07
epi.prediction_by_LM <- function(xdata,pa,pb,tval,num.d,xmean,sxx,uv,rsq){
  
  lx <- log10(xdata[,2])
  
  # predicted y
  pred.y <- pa + pb*lx
  
  # confidence interval
  ci.minus <- pa + pb*lx - tval*sqrt( (1/num.d + ((lx-xmean)^2/sxx))*uv )
  ci.plus <- pa + pb*lx + tval*sqrt( (1/num.d + ((lx-xmean)^2/sxx))*uv )
  
  # prediction interval
  pi.minus <- pa + pb*lx - tval*sqrt( (1 + (1/num.d) + ((lx-xmean)^2/sxx))*uv )
  pi.plus <- pa + pb*lx + tval*sqrt( (1 + (1/num.d) + ((lx-xmean)^2/sxx))*uv )
  
  result.x <- data.frame(date=xdata[,1], xdata=lx, prediction.y=pred.y, ci.up=ci.plus, ci.lw=ci.minus, pi.up=pi.plus, pi.lw=pi.minus)
  
  return(result.x)
  
} # end of function






