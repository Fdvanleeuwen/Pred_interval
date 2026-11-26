# Functions

# Prediction interval for a linear model
predfunc <- \(x, fit) {
  summfit <- summary(fit)
  sigma <- summfit$sigma
  xmat <- model.matrix(~.,x)
  se <- sqrt(1 + rowSums((xmat %*% summfit$cov.unscaled) * xmat))
  xfit <- xmat %*% fit$coefficients
  return(cbind(fit = xfit, var = se^2 * sigma^2))
}

bisection_mixture_interval <- function(preds, scale, df, p = c(0.025, 0.975), maxit = 20) {
  sapply(p, function(prob) {
    lo <- apply(preds + scale * qt(prob, df), 1, min)
    hi <- apply(preds + scale * qt(prob, df), 1, max)
    for (i in seq_len(maxit)) {
      mid <- (lo + hi)/2 # set midpoint of bisection
      decrease_hi <- rowMeans(pt((mid-preds)/scale, df)) > prob # check whether the midpoint exceeds
      lo[!decrease_hi] <- mid[!decrease_hi]
      hi[decrease_hi] <- mid[decrease_hi]
    }
    (lo+hi)/2
  })
}

pool_spi <- \(imp, model = NULL, alpha = 0.05) {
  impdat <- mice::complete(imp)
  train <- subset(impdat, set == "train", select = -set)
  test <- subset(impdat, set == "test", select = -c(set, Y))

  fit <- lm(Y~., train)
  predict(fit, newdata = test, interval = "prediction", level = 1-alpha)

}

pool_mpi <- \(imp, model = NULL, alpha = 0.05) {
  impdats <- mice::complete(imp, "all")
  traindats <- lapply(impdats, \(dat) subset(dat, set == "train", select = -set))
  testdats <- lapply(impdats, \(dat) subset(dat, set == "test", select = -c(set, Y)))
  
  fits <- lapply(traindats, \(dat) lm(Y~., dat))
  
  preds <- Map(predfunc, x = testdats, fit = fits)

  cbind(
    rowMeans(sapply(preds, \(x) x[,1])),
    bisection_mixture_interval(
      sapply(preds, \(x) x[,1]), 
      sapply(preds, \(x) sqrt(x[,2])), 
      df = fits[[1]]$df.residual,
      p = c(alpha/2, 1 - alpha/2)
    )
  )
}

# MI pooled with Rubin's rules (as pool_pi() in Bionom_code.R): per test
# case, the m predictions and their predictive variances are pooled with
# pool.scalar(), and the interval is a t interval with the Barnard-Rubin df
pool_pi <- \(imp, model = NULL, alpha = 0.05) {
  impdats <- mice::complete(imp, "all")
  traindats <- lapply(impdats, \(dat) subset(dat, set == "train", select = -set))
  testdats <- lapply(impdats, \(dat) subset(dat, set == "test", select = -c(set, Y)))

  fits <- lapply(traindats, \(dat) lm(Y~., dat))

  preds <- Map(predfunc, x = testdats, fit = fits)
  len = length(impdats)

  unlist(preds) |>
    array(dim = c(nrow(testdats[[1]]), 2, len)) |>
    apply(1, \(x) {
      pooled <- mice::pool.scalar(Q = x[1,], U = x[2,],
                                  n = nrow(traindats[[1]]),
                                  k = nrow(traindats[[1]]) - fits[[1]]$df.residual)
      if (is.na(pooled$b)) {
        pooled$t <- pooled$ubar
        pooled$df <- fits[[1]]$df.residual
      }
      pooled$qbar + c(0, -1, 1) * sqrt(pooled$t) * qt(1 - alpha/2, pooled$df)
    }) |>
    t()
}

gendat <- function(Ntrain, Ntest, P, rho, R2) {
  V <- rho + (1-rho) * diag(P)
  b <- rep(1, P) #1:P
  
  X <- matrix(rnorm((Ntrain+Ntest) * P), nrow = Ntrain + Ntest) %*% chol(V)
  Y <- X %*% b * c(sqrt(R2 / b %*% V %*% b)) + rnorm(Ntrain + Ntest, sd = sqrt(1-R2))
  
  list(
    train = data.frame(Y = Y[1:Ntrain,], X = X[1:Ntrain,]),
    test = data.frame(Y = Y[(Ntrain+1):(Ntrain+Ntest),], X = X[(Ntrain+1):(Ntrain+Ntest),])
  )
}

sim <- function(Ntrain, Ntest = 1000, P = 5, rho = 0.5, R2 = 0.5,
                propmiss = 0.5, patmiss = "upper.tri", 
                miss = "train", m = 10, congenial = T,
                mar_type = ("X and Y")) {
  
  miss_ind = miss
  # Generate a dataset
  obs <- gendat(Ntrain, Ntest, P, rho, R2)
  
  # store the data for easy use later
  train = obs$train
  test = obs$test
  
  # Obtain a missing pattern
  if (patmiss == "diag") {
    pattern <- 1-diag(P+1)
  } else if (patmiss == "upper.tri") {
    pattern <- (1 - upper.tri(diag(P+1)))[2:P,]
  }
  # obtain a random pattern for the missing values
  else if (patmiss == "random") {
    # Generate all combinations of 0 and 1 for P predictors
    pattern <- expand.grid(replicate(P, c(0, 1), simplify = FALSE))
    
    # Add a column Y as the first column and set it to always 1 (i.e., always observed)
    pattern <- cbind(Y = 1, pattern)
    
    # Filter out rows with all 1s or only 1 (i.e., only Y is 1)
    pattern <- pattern[rowSums(pattern) != 1 & rowSums(pattern) != (P + 1), ]
    
    # Sample P patterns (or fewer if not enough rows available)
    
    pattern <- pattern[sample(nrow(pattern), min(P, nrow(pattern))), ]
    
    # Convert to matrix
    pattern <- as.matrix(pattern)
  }
  
  # make sure that Y is not in the data used to induce the missing values
  if (mar_type == "Only X"){
    pattern = pattern[,2:(P+1)]
    train = train[,2:(P+1)]
    test = test[,2:(P+1)]
  }
  
  # enduce missing values using the missing pattern
  if (miss == "train") {
    amp <- mice::ampute(train, prop = propmiss, patterns = pattern)$amp
    miss <- dplyr::bind_rows(
      train = amp,
      test = test,
      .id = "set"
    )
    # add counter for the number of missing values
    missing_count = rep(0, nrow(test))
    
    # add Y back 
    if (mar_type == "Only X"){
      miss$Y = c(obs$train$Y, obs$test$Y)
    }
    
  } else if (miss == "test") {
    amp <- mice::ampute(test, prop = propmiss, patterns = pattern)$amp
    missing_count = rowSums(is.na(amp))
    
    miss <- dplyr::bind_rows(
      train = obs$train,
      test = amp,
      .id = "set"
    )
    
    # add Y back 
    if (mar_type == "Only X"){
      miss$Y = c(obs$train$Y, obs$test$Y)
    }
    
    miss$Y[miss$set == "test"] <- NA
    
  } else if (miss == "both") {
    miss <- mice::ampute(
      dplyr::bind_rows(train, test), 
      prop = propmiss,
      patterns = pattern
    )$amp
    miss$set <- ifelse(1:nrow(miss) <= nrow(obs$train), "train", "test")
    
    # add missing indicator
    missing_count = rowSums(is.na(miss[miss$set == "test", ]))
    
    # add Y back 
    if (mar_type == "Only X"){
      miss$Y = c(obs$train$Y, obs$test$Y)
    }
    
    miss$Y[miss$set == "test"] <- NA
    
  }
  
  # Make prediction matrix and ensure that set is not used as a predictor
  predmat <- mice::make.predictorMatrix(miss)
  predmat[,"set"] <- 0
  
  ## IMPUTATION
  
  if (congenial == F){
    # add sim with Y not in Imputation model
    predmat[,"Y"] <- 0
  }
  
  # Single using the norm.predict method
  imp1 <- mice::mice(
    miss, 
    m = 1, 
    maxit = 10,
    method = "norm.predict", 
    predictorMatrix = predmat,
    print = FALSE,
    ignore = ifelse(miss$set == "test", TRUE, FALSE)
  )
  
  # Multiple using norm method
  impm <- mice::mice(
    miss, 
    m = m, 
    maxit = 10,
    method = "norm", 
    predictorMatrix = predmat,
    print = FALSE,
    ignore = ifelse(miss$set == "test", TRUE, FALSE)
  )
  
  # Return output
  list(
    true = obs$test$Y,
    single_pi = pool_spi(imp1),
    multiple_pi = pool_mpi(impm),
    multiple_rubin = pool_pi(impm),
    missing_count = missing_count
  )
}
