# Quantile regression prediction intervals with single (SI) and multiple (MI)
# imputation, by missingness mask of the test case (the set of missing
# predictors), over 20 replications. Saves Results/quantreg_masks.Rdata, which
# Figures.Rmd plots (Figures/quantreg_masks.png).

quantreg_interval <- function(fitlist, newdata) {
  #browser()
  preds <- Map(function(fit, data) {
    predict(fit, newdata = data)
  }, fit = fitlist, data = newdata) |> simplify2array()
  P <- matrix(preds, ncol = length(fitlist[[1]]$tau)*length(fitlist))

  sapply(c(0.5, 0.025, 0.975), function(p) {
    ind <- which.min(abs(p - fitlist[[1]]$tau))

    lo <- apply(preds, 1, \(x) min(x[ind,]))
    hi <- apply(preds, 1, \(x) max(x[ind,]))
    it <- 0
    maxit <- 20

    while(it < maxit) {
      it <- it + 1
      mid <- (lo+hi)/2
      up <- rowMeans(P <= mid) < p
      lo[up] <- mid[up]; hi[!up] <- mid[!up]
    }
    (lo+hi)/2
  })
}

one_rep <- function(seed) {
  set.seed(seed)
  N <- 2000
  P <- 5
  train_x <- rnorm(N*P) |> matrix(N) %*% chol(0.5 + 0.5*diag(P))
  train_y <- train_x %*% seq(0, 1, length.out = 5) + rnorm(N)
  train_x[sample(N*P, N*2)] <- NA

  test_x <- rnorm(10*N*P) |> matrix(10*N) %*% chol(0.5 + 0.5*diag(P))
  test_y <- test_x %*% seq(0, 1, length.out = 5) + rnorm(nrow(test_x))
  test_x[sample(nrow(test_x)*P, nrow(test_x)*3)] <- NA

  dat <- rbind(
    data.frame(X = train_x, y = train_y),
    data.frame(X = test_x, y = NA)
  )
  ignore <- rep(c(FALSE, TRUE), c(nrow(train_x), nrow(test_x)))

  # MI: pmm with y in the imputation model
  imps <- dat |> mice::mice(
    m = 50, ignore = ignore, seed = seed, printFlag = FALSE
  )
  # SI: deterministic regression imputation without y in the imputation model
  predmat <- mice::make.predictorMatrix(dat)
  predmat[, "y"] <- 0
  imps_si <- dat |> mice::mice(
    m = 1, maxit = 10, method = "norm.predict", predictorMatrix = predmat,
    ignore = ignore, seed = seed, printFlag = FALSE
  )

  # quantile levels (k - 0.5) / 100: the 2.5% and 97.5% quantiles are on the
  # grid, so also with a single imputation the interval has the nominal level
  taus <- (1:100 - 0.5) / 100
  miss_patt <- is.na(test_x) |> apply(1, \(x) if (any(x)) paste(which(x), collapse = ",") else "none")

  lapply(list(Single = imps_si, Multiple = imps), function(imps) {
    imps_c <- mice::complete(imps, "all")
    train_imps <- lapply(imps_c, \(x) x[seq_len(nrow(train_x)), ])
    test_imps <- lapply(imps_c, \(x) x[seq(nrow(train_x) + 1, nrow(train_x) + nrow(test_x)), ])

    fits <- lapply(train_imps, \(x) quantreg::rq(y ~ ., tau = taus, data = x))
    predint <- quantreg_interval(fits, test_imps)

    # coverage and width by missingness mask
    data.frame(mask = miss_patt,
               covered = c(predint[,2] < test_y & test_y < predint[,3]),
               width = predint[,3] - predint[,2]) |>
      dplyr::group_by(mask) |>
      dplyr::summarise(n = dplyr::n(), coverage = mean(covered), width = mean(width))
  }) |>
    dplyr::bind_rows(.id = "method") |>
    dplyr::mutate(seed = seed)
}

# quantreg_interval() keeps all predictions in memory (about 3 GB with m = 50),
# so only a few replications at the same time
mask_res <- parallel::mclapply(1:20, one_rep, mc.cores = 3, mc.preschedule = FALSE) |>
  dplyr::bind_rows()
save(mask_res, file = "Results/quantreg_masks.Rdata")

# coverage of all test cases
mask_res |>
  dplyr::group_by(method) |>
  dplyr::summarise(coverage = weighted.mean(coverage, n))
