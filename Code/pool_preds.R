# pool predictions/intervals for linear regression models

# use prediction function for now
pred_int = function(model, data){
  preds = predict(model, newdata = data, interval = "prediction")
  return(data.frame(pred= preds[,1], PI_width = preds[,3] - preds[,2]))
}

# pred function used in sim
predfunc <- \(x, fit) {
  summfit <- summary(fit)
  sigma <- summfit$sigma
  xmat <- model.matrix(~., data = as.data.frame(x))
  se <- sqrt(1 + rowSums((xmat %*% summfit$cov.unscaled) * xmat))
  xfit <- xmat %*% fit$coefficients
  return(cbind(fit = xfit, var = se^2 * sigma^2))
}

pool.preds <- function(object, new_data, PI = T, alpha = 0.05){
  
  # do some checks (blatenly compied from pool.r2)
  call <- match.call()
  if (!is.mira(object) & !is.mipo(object)) {
    stop("The object must have class 'mira' or 'mipo'")
  }
  
  if (is.mira(object)) {
    if ((m <- length(object$analyses)) < 2) {
      stop("At least two prediction models are needed for pooling.\n")
    }
    if (class((object$analyses[[1]]))[1] != "lm") {
      stop("The pooled predictions can only be calculated for results of the 'lm' modeling function")
    }
  }
  
  # obtain the fitted models
  fits <- object %>% 
    .$analyses # extract the fitted analyses
  
  # check how many test sets there are
  if(is.data.frame(new_data)){
    new_data = list(new_data)
  } 
  
  # make sure we have the correct length
  len = max(length(new_data), length(fits))
  
  # obtain the predictions with the interval
  preds <- Map(pred_int, model = fits,  data = new_data)

  # pool the predictions
  out = unlist(preds) |>
    array(dim = c(nrow(new_data[[1]]), 2, len)) |>
    apply(1, \(x) {
      pooled <- mice::pool.scalar(Q = x[1,], U = x[2,])
      if (is.na(pooled$b)) {
        pooled$t <- pooled$ubar
        pooled$df <- fits[[1]]$df.residual
      }
      pooled$qbar + c(0, -1, 1) * qt(1 - alpha/2, pooled$df) * pooled$t 
    }) |>
    t()
  
  # only return the predictions if the PI is not needed
  if(PI){
    return(data.frame(pred = out[,1], PI_lb = out[,2], PI_ub = out[,3]))
  } else{
    return(data.frame(pred = out[,1]))
  }
}

# test function

library(mice)
library(dplyr)

# make a train and test set
train = boys[1:500,] |>
  select(c(hc, age, hgt, wgt))

test = boys[500:nrow(boys),] |>
  na.omit() |># just use complete cases 
  select(c(age, hgt, wgt))

# impute in the train set
imp <- mice(boys[1:500,], m = 10, maxit = 10, method = "norm")

# obtain prediction models
m_pred = with(imp, lm(hc ~  age + hgt + wgt) )

# obtain pooled predictions
out_test = pool.preds(m_pred, test, PI = T)

