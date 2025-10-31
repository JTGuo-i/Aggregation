
library(data.table)
library(maxLik)
library(matrixcalc)
library(dplyr)
library(gnm)
library(purrr)

# Log likelihood function
agr_logLik <- function(beta, X, y, stratum_x, period_x, stratum_y, period_y){
  ex <- exp(X %*% beta)
  
  sum_p <- aggregate(ex ~ stratum_x + period_x, FUN = sum)
  colnames(sum_p) <- c("stratum","period","sum_p")
  
  Y <- data.frame(stratum = stratum_y,period = period_y,y = y)
  #colnames(Y) <- c("stratum","period","y")
  df <- merge(sum_p,Y,by = c("stratum","period"))
  
  dta <- df %>% 
    group_by(stratum) %>% summarise(
      sum_1 = sum(y*log(sum_p)),
      sum_2 = sum(y)*log(sum(sum_p))
    )
  sum(dta$sum_1-dta$sum_2)
  
}

# Score function
d1score_ind <- function(beta, X, y, stratum_x, period_x, stratum_y, period_y){
  ex <- as.vector(exp(X %*% beta))
  sum_ex_p <- aggregate(ex ~ stratum_x + period_x,FUN = sum)
  sum_ex_s <- aggregate(ex ~ stratum_x,FUN = sum)
  id_ex <- paste0("ex",1:(dim(sum_ex_p)[2]-2))
  colnames(sum_ex_p) <- c("stratum","period",id_ex)
  colnames(sum_ex_s) <- c("stratum",id_ex)
  
  xex <- X*ex
  
  sum_xex_p <- aggregate(xex ~ stratum_x + period_x,FUN = sum)
  sum_xex_s <- aggregate(xex ~ stratum_x,FUN = sum)
  
  id_xex <- paste0("xex",1:(dim(sum_xex_p)[2]-2))
  colnames(sum_xex_p) <- c("stratum","period",id_xex)
  colnames(sum_xex_s) <- c("stratum",id_xex)
  
  Y <- data.frame(stratum = stratum_y,period = period_y,y = y)
  
  df <- merge(sum_ex_p,sum_xex_p,by = c("stratum","period"))
  df <- merge(df,Y,by = c("stratum","period"))
  
  dta <- df %>% 
    group_by(stratum) %>%
    summarise(
      z = sum(y),
      across(
        .cols = all_of(id_xex),
        .fns = ~ sum(.x*.data[["y"]]/.data[[id_ex]]),
        .names = "{.col}_new"
      )
    ) %>% 
    ungroup()
  id_sum_1 <- paste0("sum_1",1:(dim(dta)[2]-2))
  colnames(dta) <- c("stratum","z",id_sum_1)
  
  dta <- merge(dta,sum_ex_s,by = c("stratum"))
  dta <- merge(dta,sum_xex_s,by = c("stratum"))
  
  d1i <- dta[,id_sum_1] - dta[,id_xex]*dta[,"z"]/dta[,id_ex]
  return(d1i)
}

# First-order derivative function
d1func_aggr <- function(beta, X, y, stratum_x, period_x, stratum_y, period_y){
  ex <- as.vector(exp(X %*% beta))
  sum_ex_p <- aggregate(ex ~ stratum_x + period_x,FUN = sum)
  sum_ex_s <- aggregate(ex ~ stratum_x,FUN = sum)
  id_ex <- paste0("ex",1:(dim(sum_ex_p)[2]-2))
  colnames(sum_ex_p) <- c("stratum","period",id_ex)
  colnames(sum_ex_s) <- c("stratum",id_ex)
  
  xex <- X*ex
  
  sum_xex_p <- aggregate(xex ~ stratum_x + period_x,FUN = sum)
  sum_xex_s <- aggregate(xex ~ stratum_x,FUN = sum)
  
  id_xex <- paste0("xex",1:(dim(sum_xex_p)[2]-2))
  colnames(sum_xex_p) <- c("stratum","period",id_xex)
  colnames(sum_xex_s) <- c("stratum",id_xex)
  
  Y <- data.frame(stratum = stratum_y,period = period_y,y = y)
  #colnames(Y) <- c("stratum","period","y")
  
  df <- merge(sum_ex_p,sum_xex_p,by = c("stratum","period"))
  df <- merge(df,Y,by = c("stratum","period"))
  
  dta <- df %>% 
    group_by(stratum) %>%
    summarise(
      z = sum(y),
      across(
        .cols = all_of(id_xex),
        .fns = ~ sum(.x*.data[["y"]]/.data[[id_ex]]),
        .names = "{.col}_new"
      )
    ) %>% 
    ungroup()
  id_sum_1 <- paste0("sum_1",1:(dim(dta)[2]-2))
  colnames(dta) <- c("stratum","z",id_sum_1)
  
  dta <- merge(dta,sum_ex_s,by = c("stratum"))
  dta <- merge(dta,sum_xex_s,by = c("stratum"))
  
  d1i <- dta[,id_sum_1] - dta[,id_xex]*dta[,"z"]/dta[,id_ex]
  d1 <- colSums(d1i)
  
  return(d1)
}

# Second-order derivative function -- Hessian matrix
d2func_aggr <- function(beta, X, y, stratum_x, period_x, stratum_y, period_y){
  ex <- as.vector(exp(X %*% beta))
  Y <- data.frame(stratum = stratum_y,period = period_y,y = y)
  df <- data.frame(stratum = stratum_x,period = period_x,ex = ex)
  
  #part1
  df1 <- df %>% mutate(
    row_idx = row_number(),
    mat = map(row_idx, ~{
      v = X[.x,]
      tcrossprod(v)
    }),
    mat_ex = map2(mat,ex,~.x * .y)
  ) %>% 
    dplyr::select(-row_idx)
  
  df1 <- df1 %>%
    group_by(stratum,period) %>% 
    summarise(
      sum_mat = list(reduce(mat_ex,`+`)),
      sum_ex = sum(ex)
    ) %>% mutate(
      smat_1 = map2(sum_mat,sum_ex,
                    ~ .x/ .y)
    ) 
  
  df1 <- merge(df1,Y,by = c("stratum","period"))
  
  df1 <- df1 %>% mutate(
    y_smat = map2(smat_1,y,~.x*.y)
  )
  sum_1 <- reduce(df1$y_smat,`+`)
  
  #part2
  xex <- X*ex
  sum_xex <- aggregate(xex ~ stratum_x + period_x,FUN = sum)
  id_xex <- paste0("xex",1:(dim(sum_xex)[2]-2))
  colnames(sum_xex) <- c("stratum","period",id_xex)
  
  df2 <- df %>% 
    group_by(stratum,period) %>%
    summarise(
      sum_ex = sum(ex)
    )
  df2 <- merge(df2,sum_xex,by = c("stratum","period"))
  Xex <- as.matrix(df2[,id_xex])
  df2 <- df2 %>% mutate(
    row_idx = row_number(),
    mat = map(row_idx, ~{
      v = Xex[.x,]
      tcrossprod(v)
    }),
    mat2 = map2(mat,sum_ex,~.x / (.y)^2)
  ) %>% 
    dplyr::select(-row_idx)
  
  df2 <- merge(df2,Y,by = c("stratum","period"))
  df2 <- df2 %>% mutate(
    y_smat = map2(mat2,y,~.x *.y)
  )
  sum_2 <- reduce(df2$y_smat,`+`)
  
  #part3
  df3 <- df %>% mutate(
    row_idx = row_number(),
    mat = map(row_idx, ~{
      v = X[.x,]
      tcrossprod(v)
    }),
    mat_ex = map2(mat,ex,~.x * .y)
  ) %>% 
    dplyr::select(-row_idx)
  
  df3 <- df3 %>%
    group_by(stratum) %>% summarise(
      sum_mat = list(reduce(mat_ex,`+`)),
      sum_ex = sum(ex)
    ) %>% mutate(
      smat_1 = map2(sum_mat,sum_ex, ~ .x/ .y)
    )
  Y_s <- Y %>% 
    group_by(stratum) %>% summarise(
      z = sum(y)
    )
  df3 <- merge(df3,Y_s,by = c("stratum"))
  df3 <- df3 %>% mutate(
    y_smat = map2(smat_1,z,~.x * .y)
  )
  sum_3 <- reduce(df3$y_smat,`+`)
  
  #part4
  xex <- X*ex
  sum_xex_s <- aggregate(xex ~ stratum_x,FUN = sum)
  id_xex_s <- paste0("xex",1:(dim(sum_xex_s)[2]-1))
  colnames(sum_xex_s) <- c("stratum",id_xex_s)
  
  df4 <- df %>% 
    group_by(stratum) %>%
    summarise(
      sum_ex = sum(ex)
    )
  df4 <- merge(df4,sum_xex_s,by = c("stratum"))
  Xex <- as.matrix(df4[,id_xex_s])
  df4 <- df4 %>% mutate(
    row_idx = row_number(),
    mat = map(row_idx, ~{
      v = Xex[.x,]
      tcrossprod(v)
    }),
    mat2 = map2(mat,sum_ex,~.x / (.y)^2)
  ) %>% 
    dplyr::select(-row_idx)
  
  df4 <- merge(df4,Y_s,by = c("stratum"))
  df4 <- df4 %>% mutate(
    y_smat = map2(mat2,z,~.x * .y)
  )
  sum_4 <- reduce(df4$y_smat,`+`)
  
  d2 <- sum_1-sum_2-sum_3+sum_4
  return(d2)
}


return_null_model <- function(error_code, iter, logLik) {
  res <- list(coef = NULL, vcov = NULL, mle = NULL, converged = FALSE,
              X = NULL, stratum = NULL, period = NULL, disp = NULL, iter = iter,
              logLik = logLik,
              AIC = NULL,
              family = list(family=family, link="log", linkfun=function (mu) log(mu)),
              error_code = error_code)
  class(res) <- "modagr"
  return(res)
}

# Calculate dispersion parameter
dp_calculation <- function(X, beta, y, stratum_x, period_x, stratum_y, period_y){
  pred_day <- exp(X %*% beta)
  
  pred_stratum <- aggregate(pred_day,by = list(stratum_x),FUN = sum)
  colnames(pred_stratum) <- c("stratum","pred")
  
  y_stratum <- aggregate(y,by = list(stratum_y),FUN = sum)
  colnames(y_stratum) <- c("stratum","y")
  pred_stratum$stratum <- as.factor(pred_stratum$stratum)
  y_stratum$stratum <- as.factor(y_stratum$stratum)
  
  pred_stratum <- pred_stratum %>% 
    left_join(y_stratum,by = "stratum")
  pred_stratum <- pred_stratum[pred_stratum$y != 0,]
  
  pred_stratum$alpha <- pred_stratum$y/pred_stratum$pred
  
  pred_period <- aggregate(pred_day,by = list(stratum = stratum_x,period = period_x),
                           FUN = sum)
  
  colnames(pred_period) <- c("stratum","period","pred")
  pred_period <- pred_period[pred_period$stratum %in% pred_stratum$stratum,]
  pred_period$alpha <- pred_stratum$alpha[match(pred_period$stratum,pred_stratum$stratum)] 
  pred_period$pred <- pred_period$pred*pred_period$alpha
  pred_period$stratum <- as.factor(pred_period$stratum)
  
  y_period <- aggregate(y,by = list(stratum = stratum_y,period = period_y),FUN = sum)
  colnames(y_period) <- c("stratum","period","y")
  
  y_period <- y_period[y_period$stratum %in% pred_period$stratum,]
  y_period$stratum <- as.factor(y_period$stratum)
  
  pred_data <- full_join(pred_period,y_period,by = c("stratum","period"))
  pearson_resid <- (pred_data$y-pred_data$pred)/sqrt(pred_data$pred)
  dp <- sum(pearson_resid^2)/(length(y)-length(beta)-length(unique(stratum_y)))
  return(dp)
}

# Fit model
fit_aggregate <- function(Y, X, formula, family = "quasipoisson",
                          tol = 1e-8, maxit = 1000){
  # 'Y' is a data.frame with three variables: stratum, period (indicate aggregation unit) and deaths
  # 'X' is a data.frame with the exposures and covariates, as well as stratum and period that can be matched with 'Y'
  name_stratum <- names(Y)[1]
  name_period <- names(Y)[2]
  name_response <- names(Y)[3]
  
  tt <- table(X[,name_stratum],X[,name_period])
  nperiod <- as.data.frame(tt,stringsAsFactors = F)
  names(nperiod) <- c(name_stratum,name_period,"ndays")
  nperiod <- nperiod[nperiod$ndays != 0,]
  
  Yaux <- list()
  for(i in 1:nrow(Y)){
    if(is.na(Y[i,3])){
      Yaux[[i]] <- rep(NA,nperiod$ndays[i])
    } else {
      Yaux[[i]] <- rmultinom(1,Y[i,3],prob = rep(1/nperiod$ndays[i],nperiod$ndays[i]))
    }
  }
  
  dat <- data.frame(yaux = unlist(Yaux),X)
  names(dat)[which(names(dat) == "yaux")] <- name_response
  dat[,name_stratum] <- factor(dat[,name_stratum])
  
  elim_sym <- as.symbol(name_stratum)
  
  model_ini <- do.call("gnm",
                       list(formula = as.formula(formula),
                            eliminate = elim_sym,
                            family = family,
                            data = quote(dat)))
  X <- model.matrix(model_ini)
  
  error_code <- 0
  if(ncol(X) > nrow(Y)){
    cat("Error: Number of parameters is greater than number of data points \n")
    error_code <- -999
  }
  
  if(error_code == 0){
    dat2 <- dat[,c(name_stratum,name_period,name_response)]
    aa <- merge(X,dat2,by = "row.names")
    aa <- aa[match(rownames(X),aa$Row.names),]
    y <- Y[,3]
    
    #initial values
    beta <- coef(model_ini)
    mleBHHH <- maxLik(logLik = agr_logLik,grad = d1score_ind,
                      start = c(beta),method = "BHHH",
                      control = list(tol = tol,iterlim = maxit),
                      X = X,y = y,stratum_x = aa[,name_stratum],period_x = aa[,name_period],
                      stratum_y = Y[,name_stratum],period_y = Y[,name_period])
    if(is.infinite(max(vcov(mleBHHH)))){
      error_code <- -555
    }
    
    if((mleBHHH$code %in% c(1,2,8)) & error_code == 0){
      beta <- coef(mleBHHH)
      
      mle <- maxLik(logLik = agr_logLik,grad = d1func_aggr,
                    hess = d2func_aggr,
                    start = c(beta),
                    control=list(tol=tol,iterlim=maxit),
                    X=X, y=y,
                    stratum_x = aa[,name_stratum],period_x = aa[,name_period],
                    stratum_y = Y[,name_stratum],period_y = Y[,name_period])
      
      beta <- coef(mle)
      V <- vcov(mle)
      
      if(is.infinite(max(V))){
        error_code <- -555
      } else {
        if(!is.positive.definite(V,tol = 0)){
          if(is.positive.definite(V)) {
            (error_code <- -777)} else {
              error_code <- -666
            }
        }
      }
      
      if(error_code == 0){
        
        if(family == "quasipoisson"){
          #Dispersion parameter
          dp <- dp_calculation(X = X,y = y,beta = beta,
                               stratum_x = aa[,name_stratum],period_x = aa[,name_period],
                               stratum_y = Y[,name_stratum],period_y = Y[,name_period])
        } else {
          dp <- 1
        }
        
        Vdisp <- V*dp
        
        converged <- ((mle$code %in% c(1,2,8)) & error_code == 0)
        
        res <- list(coef = beta,vcov = Vdisp,mle = mle,converged = converged,
                    X = X,y = y,stratum = unlist(aa[,name_stratum]),period = unlist(aa[,name_period]),
                    disp = dp,iter = mleBHHH$iterations + mle$iterations,
                    logLik = maxLik::maxValue(mle), 
                    AIC = -2*maxLik::maxValue(mle)/dp + 2*(length(beta)+1),
                    family = list(family=family,link="log",linkfun=function (mu) log(mu)),
                    error_code = error_code)
        class(res) <- "modagr"
      } else {
        res <- return_null_model(error_code, iter=mleBHHH$iterations, logLik = maxLik::maxValue(mleBHHH))
      }
    } else {
      res <- return_null_model(error_code, iter=mleBHHH$iterations, logLik = maxLik::maxValue(mleBHHH))
    }
  } else {
    res <- return_null_model(error_code, iter=0, logLik=NULL)
  }
  return(res)
  
}


coef.modagr <- function(x,...) {
  x$coef
}

vcov.modagr <- function(x,...) {
  x$vcov
}

model.matrix.modagr <- function(x,...) {
  x$X
}

summary.modagr <- function(mod) {
  summary(mod$mle)
}
