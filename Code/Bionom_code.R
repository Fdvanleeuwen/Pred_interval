gendat <- function(Ntrain, Ntest, rho, R2) {
  
  p <- 0.5
  X1 <- rnorm(Ntrain + Ntest)
  X2 <- rbinom(Ntrain + Ntest, 1, pnorm(qnorm(p)/sqrt(1-rho^2) + rho/sqrt(1-rho^2)*X1))
  
  beta1 <- 0.1
  v <- p*(1-p)
  phi <- dnorm(qnorm(p))
  beta2 <- (-rho*phi*beta1 + sqrt(rho^2*phi^2*beta1^2 + v*(R2-beta1^2)))/v
  Y <- beta1 * X1 + beta2 * X2 + rnorm(Ntrain + Ntest, 0, sqrt(1-R2))
  
  dat <- data.frame(Y = Y, X1 = X1, X2 = factor(X2, levels = c(0,1)))
  
  list(
    train = dat[1:Ntrain,],
    test = dat[(Ntrain+1):(Ntrain+Ntest),]
  )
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

# Prediction interval for a linear model
predfunc <- \(x, fit) {
  summfit <- summary(fit)
  sigma <- summfit$sigma
  xmat <- model.matrix(~.,x)
  se <- sqrt(1 + rowSums((xmat %*% summfit$cov.unscaled) * xmat))
  xfit <- xmat %*% fit$coefficients
  return(cbind(fit = xfit, var = se^2 * sigma^2))
}

pool_pi <- \(imp, model = NULL, alpha = 0.05) {
  impdats <- mice::complete(imp, "all")
  traindats <- lapply(impdats, \(dat) subset(dat, set == "train", select = -set))
  testdats <- lapply(impdats, \(dat) subset(dat, set == "test", select = -c(set, Y)))
  
  fits <- lapply(traindats, \(dat) lm(Y~., dat))
  
  preds <- Map(predfunc, x = testdats, fit = fits)
  len = length(impdats)
  
  # fits <- lapply(impdats, \(dat) lm(Y ~ ., data = dat))
  # preds <- lapply(fits, \(fit) predfunc(Xtest, fit))
  
  unlist(preds) |>
    array(dim = c(nrow(testdats[[1]]), 2, len)) |>
    apply(1, \(x) {
      pooled <- mice::pool.scalar(Q = x[1,], U = x[2,],
                                  n = nrow(traindats[[1]]),
                                  k = nrow(traindats[[1]]) - fits[[1]]$df.residual) #nrow(traindats[[1]]) - fits[[1]]$df.residual
      if (is.na(pooled$b)) {
        pooled$t <- pooled$ubar
        pooled$df <- fits[[1]]$df.residual
      }
      pooled$qbar + c(0, -1, 1) * sqrt(pooled$t) * qt(1 - alpha/2, pooled$df)
    }) |>
    t()
}

simbimodal <- function(Ntrain, Ntest = 1000, rho = 0.5, R2 = 0.5,
                       propmiss = 0.5, miss = "train", m = 10) {
  
  miss_ind = miss

  pattern <- matrix(c(1,1,0), nrow = 1)
  weights <- matrix(c(0,1,0), nrow = 1)

  # Generate and ampute the data again when all observed X2 values in the
  # training data are of one class
  redraws <- -1
  repeat {
    redraws <- redraws + 1

    # Generate a dataset
    obs <- gendat(Ntrain, Ntest, rho, R2)

    # store the data for easy use later
    train = obs$train
    test = obs$test

    # enduce missing values using the missing pattern
    if (miss_ind == "train") {
      amp <- mice::ampute(train, prop = propmiss, patterns = pattern, weights = weights)$amp |> suppressWarnings()
      miss <- dplyr::bind_rows(
        train = amp,
        test = test,
        .id = "set"
      )

      miss$Y[miss$set == "test"] <- NA

      # add counter for the number of missing values
      missing_count = rep(0, nrow(test))

    } else if (miss_ind == "test") {
      amp <- mice::ampute(test, prop = propmiss, patterns = pattern, weights = weights)$amp |> suppressWarnings()
      missing_count = rowSums(is.na(amp))

      miss <- dplyr::bind_rows(
        train = obs$train,
        test = amp,
        .id = "set"
      )

      miss$Y[miss$set == "test"] <- NA

    } else if (miss_ind == "both") {
      miss <- mice::ampute(dplyr::bind_rows(train, test), prop = propmiss, patterns = pattern, weights = weights)$amp |> suppressWarnings()
      miss$set <- ifelse(1:nrow(miss) <= nrow(obs$train), "train", "test")

      # add missing indicator
      missing_count = rowSums(is.na(miss[miss$set == "test", ]))

      miss$Y[miss$set == "test"] <- NA

      # fix ordering
      miss <- miss[, c("set", "Y", "X1", "X2")]

    }

    # both classes observed in the training data (table() skips the NAs)
    if (all(table(miss$X2[miss$set == "train"]) > 0)) break
  }

  # Make prediction matrix and ensure that set is not used as a predictor
  predmat <- mice::make.predictorMatrix(miss)
  predmat[,"set"] <- 0
  predmat_si <- predmat
  predmat_si[,"Y"] <- 0
  
  ## IMPUTATION
  
  # SI imputes X2 by its fitted probability, which a factor cannot hold:
  # use a numeric (0/1) X2 for SI only, MI keeps the factor
  miss_si <- miss
  miss_si$X2 <- as.numeric(as.character(miss_si$X2))
  
  # Single using the norm.predict method
  imp1 <- mice::mice(
    miss_si,
    m = 1,
    maxit = 10,
    method = c("", "norm.predict", "norm.predict", "logreg.predict"),
    predictorMatrix = predmat_si,
    print = FALSE,
    ignore = ifelse(miss$set == "test", TRUE, FALSE)
  )
  
  # Multiple using pmm method
  impm <- mice::mice(
    miss, 
    m = m, 
    maxit = 10,
    method = c("", "norm", "norm", "pmm"), 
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
    missing_count = missing_count,
    redraws = redraws
  )
}

mice.impute.logreg.predict <- function(y, ry, x, wy = NULL, ...) {
  if (is.null(wy)) {
    wy <- !ry
  }
  x <- cbind(1, as.matrix(x))
  fit <- glm(y~x-1, family = binomial, subset = ry)
  #ifelse(x[wy,] %*% coef(fit) > 0, 1, 0)
  # fitted probability for the rows to impute (predict() with newdata does not
  # work here: the model is fitted on the matrix x, so newdata would be ignored)
  as.vector(plogis(x[wy, , drop = FALSE] %*% coef(fit)))
}
