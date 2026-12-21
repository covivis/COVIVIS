### EpiPredFunctionsRevised20251006.R ###
##
## required libraries 
## library("dplyr") # for mutate 
## library("magrittr") # for %<>%
## library(nleqslv)　# for nleqslv


# find shape and scale parameters used in weibull distribution from mean and standard deviation of a data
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


#back projection of disease onset counts from the number of reported cases using Monte Carlo method (Notifiable disease surveillance)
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

# generate back-projected disease onset counts from sentinel data -- 2024/08/21
generate_onset_sentinel <- function(sentineldata,xmu,xsd){  # xmu:mean, xsd:SD
  
  # find shape parameter m and scale parameter e from mean and SD, respectively.
  m <- find_me_from_sd(xmu,xsd)[1] # shape
  e <- find_me_from_sd(xmu,xsd)[2] # scale
  
  # multiply the number of reported by 100 or 1000 for following calculations
  if(100*min(sentineldata[,2])<1.0){ord<-1000}else{ord<-100}
  
  mulrep <- ord*sentineldata[,2]
  reporteddata <- data.frame(date=sentineldata[,1],reported=mulrep)
  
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
  df_gen_onset$onset <- df_gen_onset$onset/ord # restore the original order 
  df_gen_onset %<>% mutate(df_gen_onset, date=as.Date(date))
  
  df_rep_ons <- merge(reporteddata, df_gen_onset, by="date", all.x=T)
  df_rep_ons [is.na(df_rep_ons)] = 0 # NA in column onset is replaced by 0
  df_rep_ons$onset <- replace(df_rep_ons$onset,nrow(df_rep_ons),df_rep_ons$onset[nrow(df_rep_ons)-1]) 
  
  return(df_rep_ons[,-2])
}



# V-I and I-V parameters estimation by linear regression model: updated on 2025/08/19
param_estim_by_lm <- function(xdata,ydata){
  
  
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
  
}



# VI and IV predictions of disease onset counts by linear regression model: updated on 2024/10/07
epi.prediction_by_lm <- function(xdata,pa,pb,tval,num.d,xmean,sxx,uv,rsq){
  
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
  
}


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
  nn <- length(observeddata)
  
  # mean of observed onset data  
  meano <-  mean( observeddata )
  
  # sse: sum of squared errors = rss
  #sse <- rss
  sse <- sum( ( observeddata - predicteddata )^2 ) 
  
  # ssr:sum of squares due to regression
  ssr <- sum( (predicteddata - meano)^2 )
  
  # sst: sum of squares total
  sst <- sum( (observeddata - meano)^2 )
  
  # R-squared.1
  rsq1 <- 1-(sse/sst)
  
  # adjusted R-squared.1 
  #adj.rsq1 <- 1-(sse/sst)*( (nn-1)/(nn-2) )
  
  # R-squared.2
  rsq2 <- ssr/sst
  
  #return(c(rsq1,adj.rsq1,rsq2,sse,ssr,sst))
  return(c(sse,ssr,sst,rsq1,rsq2))
  
  
}



# I-V parameters estimation by epidemic model
iv.param_estim_by_em <- function(onsetdata,sewagedata){
  
  colnames(onsetdata) <- c("date", "onset") 
  colnames(sewagedata) <- c("date", "sewage") 
  
  pI <- 2/3
  tmax <- nrow(onsetdata)
  T <- tmax
  
  n_onsets <- onsetdata$onset
  
  Vt_pred <- function (t, v, omega, gamma) {
    Pvec <- exp( - omega*(1:(T-t)))
    Qvec <- exp( - gamma*(0:(t-1)))
    ret <-       (v/pI)        * sum( n_onsets[(t+1):T] * Pvec )
    ret <- ret + (v/pI)        * sum( n_onsets[t:1]     * Qvec )
    return (ret)
  }
  
  sdate <- sewagedata$date #weekly
  odate <- onsetdata$date #daily
  comdate <- which( odate %in% sdate )
  
  
  # Objective function
  eval_F_log_resid <- function(z) {
    
    vlist <- list()
    for (t in 1:(tmax-1))
      vlist[[t]] <- Vt_pred(t, z[1], z[2], z[3])
    vlist <- unlist(vlist)
    
    xandy <- na.omit( data.frame(x=vlist[comdate],y=sewagedata$sewage) )
    
    xlog <- log10(xandy$x) # predicted virus concentrations
    ylog <- log10(xandy$y) # observed virus concentrations
    
    return ( sum( (xlog - ylog)^2, na.rm=TRUE ) )
  }
  
  
  # an initial value of v in z0
  mendata <- merge(onsetdata,sewagedata,by=1) # daily data without NA
  smax <- max(mendata$sewage)
  ons_of_the_day <- mendata[mendata$sewage==smax,]$onset
  vv <- smax/ons_of_the_day
  
  # Optimization  -- minimizing with log transformed variables 
  z0 <- c(vv, 1, 1) #(v, omega, gamma)
  res_log_resid <- optim(z0, eval_F_log_resid)
  
  reg_log <- c(res_log_resid$par[1], res_log_resid$par[2], res_log_resid$par[3])
  
  
  # residual sum of squares
  rss <- eval_F_log_resid(reg_log)
  numofdata <- length(comdate)-sum(is.na(sewagedata$sewage)) #the number of data without NA
  
  # residual variance
  myv <-  rss/(numofdata-3)
  
  # residual standard deviation
  rsd <- (myv)^(1/2)
  
  
  reg_log2 <- list(
    v     = res_log_resid$par[1], 
    omega = res_log_resid$par[2],
    gamma = res_log_resid$par[3],
    rsd = rsd
  )
  
  return(reg_log2)
  
}


# V-I prediction of disease onset counts by Epidemic Model
vi.prediction_by_em <- function(sewagedata,v,omega,gamma,pr){
  
  dmin <- min(sewagedata$date)
  dmax <- max(sewagedata$date)
  
  prd <- as.integer(dmax-dmin) # period
  daydata <- as.Date( sapply(c(0:prd),function(d){ dmin+d }) )
  vdatawna <- merge(daydata,sewagedata,by=1,all=T) # virus data with NA
  colnames(vdatawna) <- c("date","sewage")
  
  sday <- vdatawna$date
  sval <- vdatawna$sewage # with NA
  
  nd <- length(sval)
  
  Ot_pred_new <- function (TT, v, omega, gamma) { 
    
    pI <- 2/3 # Fraction of symptomatic infections
    
    xlist <- c()
    t <- 1
    
    while(t<TT){
      xlist <- c( xlist, exp(-gamma*((t-1):0) ) ) # amount of virus shedding after disease onset
      xlist <- c( xlist, exp(-omega*(1:(TT-t)) )) # amount of virus shedding before disease onset
      
      t <- t+1
    }
    xlist <- c( xlist, exp(-gamma*((TT-1):0) ) )  
    
    shedd.mat <- matrix(xlist,TT,TT,byrow = T)
    
    observed.v <- sval
    
    
    if( anyNA(observed.v) ){ 
      na.val <- which(is.na(observed.v)) 
      shedd.mat <- shedd.mat[-c(na.val),-c(na.val)]
    }
    
    vna <-observed.v[!is.na(observed.v)]
    
    #solve.ons <- solve(shedd.mat,(pI/v)*vna) 
    ####### revised on 2025/07/25 #######
    solve.ons <- tryCatch({
      sol <- solve(shedd.mat, (pI/v)*vna)
      if (any(!is.finite(sol))) stop("non-finite result")
      sol
    }, error = function(e) {
      rep(NA, length(vna))
    })
    
    return (solve.ons)
    
  }# end of Ot_pred_new
  
  prediction.y <- log10( Ot_pred_new(nd, v, omega, gamma) ) # prediction onset
  
  # confidence interval
  ci.up <- prediction.y + 1.96*pr*( 1/length(prediction.y) )^(1/2) 
  ci.lw <- prediction.y - 1.96*pr*( 1/length(prediction.y) )^(1/2)
  
  # prediction interval
  pi.up <- prediction.y + 1.96*pr*( 1+( 1/length(prediction.y)) )^(1/2) 
  pi.lw <- prediction.y - 1.96*pr*( 1+( 1/length(prediction.y)) )^(1/2)
  
  pred.data <- data.frame("date"=na.omit(vdatawna)$date,"sewage"=log10(na.omit(vdatawna)$sewage),prediction.y, ci.up, ci.lw, pi.up, pi.lw)
  
  return(pred.data)
  
} # end of function




# I-V prediction of virus concentrations from cases with disease onset by Shedding profile model (epidemic model)
iv.prediction_by_em <- function(onsetdata,v,omega,gamma,pr){
  
  colnames(onsetdata) <- c("date", "onset") 
  
  pI <- 2/3
  tmax <- nrow(onsetdata)
  T <- tmax
  
  n_onsets <- onsetdata$onset # a list of the number of onsets
  odate <- onsetdata$date #daily # a list of date
  
  Vt_pred <- function (t, v, omega, gamma) {
    Pvec <- exp( - omega*(1:(T-t)))
    Qvec <- exp( - gamma*(0:(t-1)))
    ret <-       (v/pI)        * sum( n_onsets[(t+1):T] * Pvec ) 
    ret <- ret + (v/pI)        * sum( n_onsets[t:1]     * Qvec )
    return (ret)
  }
  
  nolog_prediction.v <- sapply(1:tmax,v=v, omega=omega, gamma=gamma, Vt_pred)
  prediction.v <- log10(nolog_prediction.v)
  
  
  # confidence interval
  ci.up <- prediction.v + 1.96*pr*( 1/length(prediction.v) )^(1/2) 
  ci.lw <- prediction.v - 1.96*pr*( 1/length(prediction.v) )^(1/2)
  
  # prediction interval
  pi.up <- prediction.v + 1.96*pr*( 1+( 1/length(prediction.v)) )^(1/2) 
  pi.lw <- prediction.v - 1.96*pr*( 1+( 1/length(prediction.v)) )^(1/2)
  
  logons <- log10(onsetdata$onset)
  logons.na <- replace(logons, which(is.infinite(logons) & (logons < 0)), 0)
  
  pred.data <- na.omit( data.frame("date"=onsetdata$date,"onset"=logons.na,"predicted.v"=prediction.v, ci.up, ci.lw, pi.up, pi.lw) )
  
  return(pred.data)
  
} 


# V-I parameters estimation by Shedding Profile Model --update on 2025/06/16
vi.param_estim_by_spm <- function(sewagedata,onsetdata){
  
  mi <- min(onsetdata$date)
  ma <- max(onsetdata$date)
  
  medata <- merge(onsetdata,sewagedata,by=1, all=T) # daily data with NA
  colnames(medata) <- c("date","onset","sewage") 
  xy.data <- medata[(mi<=medata$date & medata$date<=ma),]
  
  sval <- xy.data$sewage
  oval <- xy.data$onset
  
  T <- nrow(xy.data)
  
  ## incubation period (Linton et al, 2020)
  inc_fit = list(1.519, 0.615) # list(meanlog = 1.519, sdlog = 0.615)
  
  
  ## Shedding Profile Model ###
  shedding_profile <- function(x, v, m, sigma) {
    return( (v*exp(-(x-m)^2/(2*sigma^2))) ) # revised
  }
  
  # Ot_pred <- function (TT, v, omega, gamma) { 
  Ot_pred <- function (TT, v, m, sigma) { 
    
    pI <- 2/3 # Fraction of symptomatic infections
    
    Vt_pred_profile <- function (t, v, m, sigma) {
      Pvec <- shedding_profile(t-(1:TT), v, m, sigma)
      return(Pvec)
    } 
    
    xlist <- list()
    for (t in 1:TT) 
      xlist[[t]] <- Vt_pred_profile(t, v, m, sigma)  
    xlist <- unlist(xlist)
    
    shedd.mat <- matrix(xlist,TT,TT,byrow = T) # shedding curve matrix (t=1:T)
    
    observed.v <- sval
    
    if( anyNA(observed.v) ){  # remove NaN data from shedd.mat
      na.val <- which(is.na(observed.v)) 
      shedd.mat <- shedd.mat[-c(na.val),-c(na.val)]
    }
    
    vna <-observed.v[!is.na(observed.v)] # remove NaN data from observed.v
    
    ####### revised on 2025/07/23 #######
    solve.ons <- tryCatch({
      sol <- solve(shedd.mat, (pI/v)*vna)
      if (any(!is.finite(sol))) stop("non-finite result")
      sol
    }, error = function(e) {
      rep(NA, length(vna))
    })
    
    
    return (solve.ons)
    
  } #Ot_pred end
  
  
  eval_F_log_resid_Ot <- function(z) {
    
    p <- Ot_pred(T,z[1],z[2],z[3]) # predicted onset 
    ####### revised on 2025/07/23 #######
    if (any(!is.finite(p))) return(1e10) # error handling
    
    q <- if (anyNA(sval)) oval[-which(is.na(sval))] else oval # observed onset 
    
    #p <- replace(p,which(p<=0),1) 
    p[p <= 0] <-  1e-6
    q[q <= 0] <-  1e-6
    plog <- log10(p)
    qlog <- log10(q)
    
    return ( sum( (plog - qlog)^2 ) ) 
  }
  
  # an initial value of v in z0
  mendata <- merge(onsetdata,sewagedata,by=1) # daily data without NA
  mendata <- na.omit(mendata)  # remove NA from sewagedata
  colnames(mendata) <- c("date","onset","sewage") 
  smax <- max(mendata$sewage)
  ons_of_the_day <- mendata[mendata$sewage==smax,]$onset
  vv <- smax/ons_of_the_day
  
  # minimizing with log transformed variables
  #z0 <- c(vv, 0.1, 0.9) #( v, m, sigma)
  z0 <- c(vv, inc_fit[1], inc_fit[2]) #( v, m, sigma)
  
  #res_log_resid_Ot <- optim(z0, eval_F_log_resid_Ot,method="CG")
  ####### revised on 2025/07/23 #######
  res_log_resid_Ot <- optim(
    z0,
    eval_F_log_resid_Ot,
    method = "L-BFGS-B",
    lower = c(1e-5, 0.01, 0.01),  # lower: v, m, sigma
    upper = c(vv*10, 100, 100)  # upper: v, m, sigma
  )
  
  
  # optimized parameters and predictor
  reg_log <- c(res_log_resid_Ot$par[1],res_log_resid_Ot$par[2],res_log_resid_Ot$par[3])
  
  # the number of data used with calculations
  numofdata <- T-sum(is.na(sval)) #the number of data without NA
  
  # residual sum of squares
  rss <- eval_F_log_resid_Ot(reg_log)
  
  # residual variance
  myv <-  rss/(numofdata-3)
  
  # residual standard deviation
  rsd <- (myv)^(1/2)
  
  
  # #### R-squared #### (added on 2025/06/16)
  
  # observed onset data
  onso <- mendata$onset
  #onso <- replace(onso, which(onso<=0),1e-6)  # replace zero data with non-zero data
  #onso.l <- log10( onso ) 
  
  # predicted onset data
  prdo <- Ot_pred(T, reg_log[1], reg_log[2], reg_log[3])
  #prdo <- replace(prdo,which(prdo<=0),1e-6)
  #prdo.l <- log10( prdo ) 
  
  ## 小さな値(<0.1/7)を切り捨て
  trncdata <- data.frame( cbind(onso,prdo) )
  trncdata <- trncdata[ ! (trncdata$prdo<(0.1/7) | trncdata$onso<(0.1/7)), ]
  
  #rsq <- Rsquared(onso.l,prdo.l)
  rsq <- Rsquared(log10(trncdata$onso),log10(trncdata$prdo))
  
  #rsq <- Rsquared(onso.l,prdo.l)
  
  # # output list
  # reg_log2 <- list(
  #   v     = res_log_resid_Ot$par[1],
  #   m     = res_log_resid_Ot$par[2],
  #   sigma = res_log_resid_Ot$par[3],
  #   rsd = rsd,
  #   rsq1 = rsq[1], # R-squared.1: 1-(SSE/SST)
  #   rsq2 = rsq[2] # R-squared.2: SSR/SST
  # )
  
  # output list
  reg_log2 <- list(
    v     = res_log_resid_Ot$par[1],
    m     = res_log_resid_Ot$par[2],
    sigma = res_log_resid_Ot$par[3],
    rsd = rsd,
    SSE = rsq[1], # SSE
    SSR = rsq[2], # SSR
    SST = rsq[3], # SST
    rsq1 = rsq[4], # R-squared.1: 1-(SSE/SST)
    rsq2 = rsq[5] # R-squared.2: SSR/SST
  )
  
  ### plot shedding curve ####
  xval <- seq(-10,10,0.1)
  plot(xval, shedding_profile(xval, reg_log2$v, reg_log2$m, reg_log2$sigma), type="l", main="Estimating shedding curve: fitting log scaled data", xlab="days from onset", ylab="Virus shedding")
  abline(v=0,lty=3)
  abline(v=reg_log2$m,lty=3,col="red3")
  
  return(reg_log2)
  
}


# V-I prediction of disease onset counts by Shedding Profile Model
vi.prediction_by_spm <- function(sewagedata,v,m,sigma,pr){
  
  dmin <- min(sewagedata$date)
  dmax <- max(sewagedata$date)
  
  prd <- as.integer(dmax-dmin) # period
  daydata <- as.Date( sapply(c(0:prd),function(d){ dmin+d }) )
  vdatawna <- merge(daydata,sewagedata,by=1,all=T) # virus data with NA
  colnames(vdatawna) <- c("date","sewage")
  
  sday <- vdatawna$date
  sval <- vdatawna$sewage # with NA
  
  nd <- length(sval)
  
  ## incubation period (Linton et al, 2020)
  inc_fit = list(1.519, 0.615) # list(meanlog = 1.519, sdlog = 0.615)
  
  ### Shedding Profile Model ### 
  shedding_profile <- function(x, v, m, sigma) {
    return( (v*exp(-(x-m)^2/(2*sigma^2))) ) # revised
  }
  
  # Ot_pred <- function (TT, v, omega, gamma) { 
  Ot_pred <- function (TT, v, m, sigma) { 
    
    pI <- 2/3 # Fraction of symptomatic infections
    
    Vt_pred_profile <- function (t, v, m, sigma) {
      Pvec <- shedding_profile(t-(1:TT), v, m, sigma)
      return(Pvec)
    } 
    
    xlist <- list()
    for (t in 1:TT) 
      xlist[[t]] <- Vt_pred_profile(t, v, m, sigma)  
    xlist <- unlist(xlist)
    
    shedd.mat <- matrix(xlist,TT,TT,byrow = T) # shedding curve matrix (t=1:T)
    
    observed.v <- sval
    
    if( anyNA(observed.v) ){  # remove NaN data from shedd.mat
      na.val <- which(is.na(observed.v)) 
      shedd.mat <- shedd.mat[-c(na.val),-c(na.val)]
    }
    
    vna <-observed.v[!is.na(observed.v)] # remove NaN data from observed.v
    
    ####### revised on 2025/07/25 #######
    solve.ons <- tryCatch({
      sol <- solve(shedd.mat, (pI/v)*vna)
      if (any(!is.finite(sol))) stop("non-finite result")
      sol
    }, error = function(e) {
      rep(NA, length(vna))
    })
    
    
    return (solve.ons)
    #return (pI)
    
  } #Ot_pred end
  
  
  
  #prediction.y <- log10( Ot_pred_new(nd, v, omega, gamma) ) # prediction onset
  prediction.y <- log10( Ot_pred(nd,v,m,sigma) ) # prediction onset
  
  # confidence interval
  ci.up <- prediction.y + 1.96*pr*( 1/length(prediction.y) )^(1/2) 
  ci.lw <- prediction.y - 1.96*pr*( 1/length(prediction.y) )^(1/2)
  
  # prediction interval
  pi.up <- prediction.y + 1.96*pr*( 1+( 1/length(prediction.y)) )^(1/2) 
  pi.lw <- prediction.y - 1.96*pr*( 1+( 1/length(prediction.y)) )^(1/2)
  
  pred.data <- data.frame("date"=na.omit(vdatawna)$date,"sewage"=log10(na.omit(vdatawna)$sewage),prediction.y, ci.up, ci.lw, pi.up, pi.lw)
  
  return(pred.data)
  
} # end of function






