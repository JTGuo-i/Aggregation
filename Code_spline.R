
library(nloptr)
library(mgcv)

# Weight of previous study ----------------------------------------------------------

## Construct a gamma distribution based on available statistics of exposure (mean, standard deviation, and quantile)
estimate_gamma <- function(
    mean_val = NA, sd_val = NA, median_val = NA, iqr_val = NA,
    q5 = NA, q95 = NA, q10 = NA, q90 = NA, q25 = NA, q75 = NA
) {
  # Objective function
  objective <- function(params) {
    k <- params[1]
    theta <- params[2]
    
    # Theoretical statistics
    theor_mean <- k * theta
    theor_sd <- sqrt(k) * theta
    theor_median <- qgamma(0.5, shape = k, scale = theta)
    theor_iqr <- qgamma(0.75, shape = k, scale = theta) - qgamma(0.25, shape = k, scale = theta)
    
    if (!is.na(q5)) theor_q5 <- qgamma(0.05, shape = k, scale = theta)
    if (!is.na(q95)) theor_q95 <- qgamma(0.95, shape = k, scale = theta)
    if (!is.na(q10)) theor_q10 <- qgamma(0.10, shape = k, scale = theta)
    if (!is.na(q90)) theor_q90 <- qgamma(0.90, shape = k, scale = theta)
    if (!is.na(q25)) theor_q25 <- qgamma(0.25, shape = k, scale = theta)
    if (!is.na(q75)) theor_q75 <- qgamma(0.75, shape = k, scale = theta)
    
    # Error-weight loss function between theoretical statistics and reported statistics
    error <- 0
    if (!is.na(mean_val)) error <- error + (theor_mean - mean_val)^2*5 
    if (!is.na(sd_val)) error <- error + (theor_sd - sd_val)^2*5 
    if (!is.na(median_val)) error <- error + (theor_median - median_val)^2
    if (!is.na(iqr_val)) error <- error + (theor_iqr - iqr_val)^2  *2
    if (!is.na(q5)) error <- error + (theor_q5 - q5)^2 *0.5 
    if (!is.na(q95)) error <- error + (theor_q95 - q95)^2 *0.5
    if (!is.na(q10)) error <- error + (theor_q10 - q10)^2 *0.5
    if (!is.na(q90)) error <- error + (theor_q90 - q90)^2 *0.5
    if (!is.na(q25)) error <- error + (theor_q25 - q25)^2 *0.5
    if (!is.na(q75)) error <- error + (theor_q75 - q75)^2 *0.5
    
    return(error)
  }
  
  # Initial value
  if (!is.na(mean_val) && !is.na(sd_val)) {
    k_init <- (mean_val / sd_val)^2
    theta_init <- sd_val^2 / mean_val
  } else if (!is.na(median_val) && !is.na(iqr_val)) {
    k_init <- (median_val / iqr_val)^2 * 1.5  
    theta_init <- iqr_val / (qgamma(0.75, k_init) - qgamma(0.25, k_init))
  } else if(!is.na(mean_val) && !is.na(iqr_val)){
    k_init <- (mean_val / iqr_val)^2
    theta_init <- iqr_val / (qgamma(0.75, k_init) - qgamma(0.25, k_init))
  } else if(!is.na(mean_val)){
    k_init <- mean_val 
    theta_init <- 1
  } else {
    k_init <- median_val
    theta_init <- 1
  }
  
  # Constrained Optimization: minimize the weighted loss function
  result <- nloptr(
    x0 = c(k_init, theta_init),
    eval_f = objective,
    lb = c(1e-6, 1e-6),
    ub = c(Inf, Inf),
    opts = list(
      algorithm = "NLOPT_LN_COBYLA",
      xtol_rel = 1e-8,
      maxeval = 2000
    )
  )
  
  return(list(
    k = result$solution[1],
    theta = result$solution[2],
    goodness = objective(result$solution)
  ))
}


## calculate weight
w_calculate_paper <- function(k,theta,ndigits){
  max_x <- qgamma(0.999999,shape = k,scale = theta)
  x_w <- seq(0,max_x,1/ndigits)
  w <- c()
  mu <- k*theta
  f <- function(x){
    x*dgamma(x,shape = k,scale = theta)
  }
  for(i in 1:length(x_w)){
    if(i == length(x_w)){
      tmp_w <- 0
    } else {
      tmp_w <- integrate(f,lower = x_w[i],upper = max_x)$value - mu*(1-pgamma(x_w[i],shape = k,scale = theta))
    }
    w <- c(w,tmp_w)
  }
  var <- k*theta^2
  w <- w/var/ndigits
  tmp <- data.frame(x_w = x_w,w = w)
}


# Weight of data ----------------------------------------------------------
w_calculate_data <- function(x,ndigits){
  # 'x' is the exposure value used for effect estimation
  fn <- ecdf(x)
  
  mu <- mean(x)
  x_w <- seq(min(x),max(x),1/ndigits)
  w <- c()
  
  for(j in 1:length(x_w)){
    if(length(x[which(x > x_w[j])]) == 0){
      tmp_w <- 0
    }else{
      tmp_w <- (mean(x[which(x > x_w[j])])-mu)*(1-fn(x_w[j]))
    }
    w <- c(w,tmp_w)
  }
  w <- w/var(x)/ndigits
  tmp <- data.frame(x_w = x_w,w = w)
  return(tmp)
}


# Calculate weighted splines ----------------------------------------------
spline_generate <- function(x_w,w){
  # 'x_w' is the exposure value used for spline generation
  # 'w' is the weight of the exposure value
  # 'x_w' and 'w' can be obtained from the above function
  
  bs_co <- predict(bm,newdata = data.frame(x = x_w),type = "lpmatrix") # 'bm' is a predefined model that generates splines
  bs_w <- colSums(w*bs_co)
  coef_tmp <- data.frame(t(bs_w))
  colnames(coef_tmp) <- c(paste0("wbs_",1:dim(coef_tmp)[2]))
  return(coef_tmp)
}


