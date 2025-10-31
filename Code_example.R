
library(lubridate)
library(gnm)
library(dplyr)
library(purrr)

source("aggregated_function_condition.R")

# Daily data ---------------------------------------------------------------
load("data_example.RData")

Y <- data$data_daily
X <- data$X

dta <- X %>% 
  left_join(Y,by = "date")

# Indicate stratum
dta$stratum <- year(dta$date)*1000 + month(dta$date)*10 + wday(dta$date)
dta$stratum <- as.factor(dta$stratum)

formula <- deaths ~ x1 + x2
model_daily <- gnm(formula = formula,eliminate = stratum,
                   data = dta,family = "quasipoisson")

print(summary(model_daily))


# Weekly data -----------------------------------------------------------
load("data_example.RData")

Y <- data$data_weekly
X <- data$X

# Indicate period (aggregation unit) and stratum
ds <- as.Date(unlist(Y$date_list))
start_date <- min(ds)

Y <- Y %>% 
  mutate(
    days = as.integer(as.Date(Y$date_begin)-start_date),
    period = days %/% 7 + 1,
    stratum = (period-1) %/% 4 + 1
  )
  
X <- X %>% 
  mutate(
    days = as.integer(X$date-start_date),
    period = days %/% 7 + 1,
    stratum = (period-1) %/% 4 + 1
  )

Y <- data.frame(Y[,c("stratum","period","deaths")])

Y <- Y[order(Y$period),]
X <- X[order(X$period),]

# Fit model
formula <- deaths ~ x1 + x2
model_weekly <- fit_aggregate(Y = Y,X = X,formula = formula)

# Check convergence
print(model_weekly$converged)
print(summary(model_weekly))


# Data by day of the week -----------------------------------------------
load("data_example.RData")

Y <- data$data_wday
X <- data$X

# Indicate period (aggregation unit) and stratum
Y$stratum <- Y$year*1000 + Y$month*10
X$stratum <- year(X$date)*1000 + month(X$date)*10
Y$period <- Y$year*1000 + Y$month*10 + Y$weekday
X$period <- year(X$date)*1000 + month(X$date)*10 + wday(X$date)

Y <- data.frame(Y[,c("stratum","period","deaths")])
Y <- Y[order(Y$period),]
X <- X[order(X$period),]

# Fit model
formula <- deaths ~ x1 + x2
model_wday <- fit_aggregate(Y = Y,X = X,formula = formula)

# Check convergence
print(model_wday$converged)
print(summary(model_wday))
