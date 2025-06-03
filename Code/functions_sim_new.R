# Functions_test


# ONLY USE WHEN THE STEF HAS UPDATED THE MICE METHODS 
# TASKS ARGUMENT DOES NOT WORK WITH NORM OR NORM.PREDICT


# Prediction interval for a linear model
predfunc <- \(x, fit) {
  summfit <- summary(fit)
  sigma <- summfit$sigma
  xmat <- model.matrix(~.,x)
  se <- sqrt(1 + rowSums((xmat %*% summfit$cov.unscaled) * xmat))
  xfit <- xmat %*% fit$coefficients
  return(cbind(fit = xfit, var = se^2 * sigma^2))
}

pool_pi <- \(traindats, testdats , model = NULL, alpha = 0.05) {
  testdats <- lapply(testdats, \(dat) subset(dat, select = -Y))
  
  fits <- lapply(traindats, \(dat) lm(Y~., dat))

  preds <- Map(predfunc, x = testdats, fit = fits)
  len = max(length(traindats), length(testdats)) # to obtain m 
  
  # fits <- lapply(impdats, \(dat) lm(Y ~ ., data = dat))
  # preds <- lapply(fits, \(fit) predfunc(Xtest, fit))
  
  unlist(preds) |>
    array(dim = c(nrow(testdats[[1]]), 2, len)) |>
    apply(1, \(x) {
      pooled <- mice::pool.scalar(Q = x[1,], U = x[2,])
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
                miss = "train", m = 10) {

  # Generate a dataset
  obs <- gendat(Ntrain, Ntest, P, rho, R2)
  
  # Obtain a missing pattern
  if (patmiss == "diag") {
    pattern <- 1-diag(P+1)
  } else if (patmiss == "upper.tri") {
    pattern <- (1 - upper.tri(diag(P+1)))[2:P,]
  }
  
  # enduce missing values using the missing pattern
  if (miss == "train") {
    amp <- mice::ampute(obs$train, prop = propmiss, patterns = pattern)$amp
    miss <- dplyr::bind_rows(
      train = amp,
      test = obs$test,
      .id = "set"
    )
    missing_count = rep(0, nrow(obs$test))
    
  } else if (miss == "test") {
    amp <- mice::ampute(obs$test, prop = propmiss, patterns = pattern)$amp
    missing_count = rowSums(is.na(amp))
    amp[, "Y"] <- NA
    
    miss <- dplyr::bind_rows(
      train = obs$train,
      test = amp,
      .id = "set"
    )
  } else if (miss == "both") {
    miss <- mice::ampute(
      dplyr::bind_rows(obs$train, obs$test), 
      prop = propmiss,
      patterns = pattern
    )$amp
    miss$set <- ifelse(1:nrow(miss) <= nrow(obs$train), "train", "test")
    
    # add missing indicator
    missing_count = rowSums(is.na(miss[miss$set == "test", ]))
    
    miss$Y[miss$set == "test"] <- NA

  }
  
  
  # Make prediction matrix and ensure that set is not used as a predictor

  train_df = miss[miss$set == "train", ] |>
    subset(select = -set)
  
  test_df = miss[miss$set == "test", ] |>
    subset(select = -set)
  
  predmat <- mice::make.predictorMatrix(train_df)
  
 # Single using the norm.predict method
    imp1 <- mice::mice(
      train_df, 
      m = 1, 
      maxit = 10,
      method = "pmm",  #norm.predict
      predictorMatrix = predmat,
      print = FALSE,
      tasks = "train"
    )
    
    # obtain training data
    train_imp <- mice::complete(imp1, "all")
    
    # get test data in the right format
    test_df = coerce.data(test_df, imp1$models) #coerce.newdata
    
    # obtain imputations for test data
    filled <- mice(test_df, tasks = "fill",
                   models = imp1$models, seed = 1, print = FALSE, m = m )
    test_imp <- complete(filled, "all")
    
    # Multiple using norm method
    impm <- mice::mice(
      train_df, 
      m = 1, 
      maxit = 10,
      method = "pmm", 
      predictorMatrix = predmat,
      print = FALSE,
      tasks = "train"
    )
    
    train_imp_m <- mice::complete(impm, "all")
    
    filled_m <- mice(test_df, tasks = "fill", models = impm$models, seed = 1, print = FALSE, m = m )
    test_imp_m <- complete(filled_m, "all")
    
  
  # Return output
  list(
    true = obs$test$Y,
    single_pi = pool_pi(train_imp, test_imp),
    multiple_pi = pool_pi(train_imp_m, test_imp_m),
    missing_count = missing_count
  )
}


test <- sim(Ntrain = 100, Ntest = 1000, P = 5, rho = 0.5, R2 = 0.5,
                  propmiss = 0.5, patmiss = "upper.tri", 
                  miss = "train", m = 10)


