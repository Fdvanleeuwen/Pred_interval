# FEV example: 95% prediction intervals (PIs) when predictors are missing.
# Single imputation (SI) and multiple imputation pooled as a mixture (MI) are
# compared with the model fitted on the complete data, using k-fold CV.

source("functions 1.R") # predfunc(), bisection_mixture_interval()
library(dplyr)
library(ggplot2)
library(patchwork)

## Settings --------------------------------------------------------------------
n_amp <- 10           # number of amputations (repetitions of the CV) per scenario
prop_miss <- 0.5     # proportion of incomplete rows
k <- 10               # number of CV folds
m <- 20               # number of imputations (MI)
maxit <- 10          # number of mice iterations (SI and MI)
# imputation methods for numeric variables, binary factors, unordered and ordered
# factors (mice's defaultMethod); SI imputes predicted values / most likely categories
mi_method <- c("norm", "pmm", "pmm", "polr")
si_method <- c("norm.predict", rep("polyreg.predict", 3))
# missing values in the training data ("train", Dev), the test data ("test", Depl) or both
miss_in <- c("train", "test", "both")
n_cores <- max(1, parallel::detectCores() - 2)

## Data: the outcome is called Y, all other columns are predictors -------------
Hmisc::getHdata(FEV)
df_full <- subset(FEV, select = -id)
names(df_full)[names(df_full) == "fev"] <- "Y"
log_y <- TRUE
if (log_y) df_full$Y <- log(df_full$Y)

## Functions -------------------------------------------------------------------

# MAR amputation of the predictors (one missing predictor per incomplete row) in
# all rows ("both"), the training rows ("train") or the test rows ("test")
ampute_func <- function(df_full, prop_miss, miss_in, fold) {
  x <- subset(df_full, select = -Y)
  rows <- switch(miss_in, both = seq_len(nrow(x)), train = -fold, test = fold)
  # ampute() needs numeric data: factors enter the weighted sum scores as their codes
  amp <- mice::ampute(data.matrix(x[rows, ]), prop = prop_miss, mech = "MAR")$amp
  x[rows, ][is.na(amp)] <- NA
  x
}

# SI for factors: the most likely category under a multinomial (for two
# categories: logistic) regression
mice.impute.polyreg.predict <- function(y, ry, x, wy = NULL, ...) {
  if (is.null(wy)) wy <- !ry
  x <- as.data.frame(x)
  fit <- nnet::multinom(y ~ ., data = cbind(y = y, x)[ry, ], trace = FALSE, maxit = 500)
  factor(predict(fit, newdata = x[wy, , drop = FALSE], type = "class"), levels = levels(y))
}

# SI and MI of the training and test rows. The imputation models are fitted on
# the training rows only (ignore); Y of the test rows is unknown, and SI leaves
# Y out of the imputation models
impute <- function(x_train, x_test, y_train, m, maxit, mi_method, si_method) {
  d <- rbind(data.frame(Y = y_train, x_train), data.frame(Y = NA, x_test))
  ignore <- rep(c(FALSE, TRUE), c(nrow(x_train), nrow(x_test)))
  si_predmat <- mice::make.predictorMatrix(d)
  si_predmat[, "Y"] <- 0
  list(
    si = mice::mice(d, m = 1, maxit = maxit, defaultMethod = si_method,
                    predictorMatrix = si_predmat, ignore = ignore, printFlag = FALSE),
    mi = mice::mice(d, m = m, maxit = maxit, defaultMethod = mi_method,
                    ignore = ignore, printFlag = FALSE)
  )
}

# PIs for the test (ignored) rows from the single imputed data set
pool_spi <- function(imp, alpha = 0.05) {
  impdat <- mice::complete(imp)
  train <- subset(impdat, !imp$ignore)
  test <- subset(impdat, imp$ignore, select = -Y)
  predict(lm(Y ~ ., train), newdata = test, interval = "prediction", level = 1 - alpha)
}

# PIs for the test rows: quantiles of the mixture of the m predictive distributions
pool_mpi <- function(imp, alpha = 0.05) {
  impdats <- mice::complete(imp, "all")
  traindats <- lapply(impdats, \(dat) subset(dat, !imp$ignore))
  testdats <- lapply(impdats, \(dat) subset(dat, imp$ignore, select = -Y))
  fits <- lapply(traindats, \(dat) lm(Y ~ ., dat))
  preds <- Map(predfunc, x = testdats, fit = fits)
  means <- sapply(preds, \(x) x[, 1])
  sds <- sapply(preds, \(x) sqrt(x[, 2]))
  cbind(rowMeans(means),
        bisection_mixture_interval(means, sds, df = fits[[1]]$df.residual,
                                   p = c(alpha / 2, 1 - alpha / 2)))
}

# one CV run of one scenario: SI, MI and complete-data PIs for every row
run <- function(df_full, miss_in, k, prop_miss, m, maxit, mi_method, si_method) {
  folds <- caret::createFolds(df_full$Y, k = k)
  res <- lapply(folds, \(fold) {
    x_miss <- ampute_func(df_full, prop_miss, miss_in, fold)
    imp <- impute(x_miss[-fold, ], x_miss[fold, ], df_full$Y[-fold], m, maxit,
                  mi_method, si_method)
    pis <- list(
      SI = pool_spi(imp$si),
      MI = pool_mpi(imp$mi),
      `Complete data` = predict(lm(Y ~ ., df_full[-fold, ]), df_full[fold, ],
                                interval = "prediction")
    )
    # the missing predictor of each test row
    pattern <- apply(is.na(x_miss[fold, ]), 1, \(r) if (any(r)) names(r)[r] else "none")
    bind_rows(lapply(pis, \(p) data.frame(pattern, Y = df_full$Y[fold], fit = p[, 1],
                                          lwr = p[, 2], upr = p[, 3], row.names = NULL)),
              .id = "method")
  })
  bind_rows(res, .id = "fold")
}

log_to_exp <- function(res) {
  res %>%
    mutate(across(c(Y, fit, lwr, upr), exp),
           sq_error = (Y - fit)^2,
           covered = Y >= lwr & Y <= upr,
           width = upr - lwr)
}


## Run the CV ------------------------------------------------------------------
# one job per amputation x scenario; seed = amputation, so the scenarios share the folds
seed <- 123
jobs <- expand.grid(amp = seq_len(n_amp), miss_in = miss_in, stringsAsFactors = FALSE)
res <- pbapply::pblapply(seq_len(nrow(jobs)), \(j) {
  set.seed(seed+j)
  out <- run(df_full, jobs$miss_in[j], k, prop_miss, m, maxit, mi_method, si_method)
  cbind(jobs[j, ], out, row.names = NULL)
}, cl = n_cores)
failed <- Filter(\(x) inherits(x, "try-error"), res)  # errors in parallel jobs
if (length(failed)) stop(failed[[1]])
cv_res <- bind_rows(res)
if (log_y) cv_res <- log_to_exp(cv_res)



saveRDS(cv_res, "fev_example_results.rds")

## Summaries -------------------------------------------------------------------
# missing predictors ordered by the size of their effect (the SD of their term
# in the linear predictor)
term_sd <- apply(predict(lm(Y ~ ., df_full), type = "terms"), 2, sd)
cv_res <- cv_res |>
  mutate(pattern = factor(pattern, c("none", names(sort(term_sd, decreasing = TRUE)))),
         method = factor(method, c("Complete data", "SI", "MI"),
                         c("Complete data (no missings)", "Single imputation",
                           "Multiple (mixture)")),
         miss_in = factor(miss_in, c("train", "test", "both"), c("Dev", "Depl", "Both")))

summarise_metrics <- function(data, ...) {
  data |>
    group_by(miss_in, ..., method) |>
    summarise(n = n(), mse = mean((Y - fit)^2), coverage = mean(lwr <= Y & Y <= upr),
              coverage_se = sd(tapply(lwr <= Y & Y <= upr, amp, mean)) / sqrt(n_distinct(amp)), width = mean(upr - lwr),
              .groups = "drop")
}
summary_by_pattern <- summarise_metrics(cv_res, pattern)
summary_overall <- summarise_metrics(cv_res, incomplete = pattern != "none")
print(as.data.frame(summary_by_pattern), digits = 3)
print(as.data.frame(summary_overall), digits = 3)


## Figure ----------------------------------------------------------------------
dodge <- position_dodge(width = 0.6)
plot_metric <- function(y, ylab) {
  ggplot(summary_by_pattern, aes(pattern, .data[[y]], colour = method, shape = method)) +
    geom_point(size = 2, position = dodge) +
    facet_grid(. ~ miss_in, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = c("grey55", "yellow2", "#000077")) +
    labs(x = NULL, y = ylab, colour = NULL, shape = NULL) +
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom", legend.text = element_text(size = rel(1)),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}
p_coverage <- plot_metric("coverage", "Coverage") +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(ymin = coverage - qt(0.975, n_amp - 1) * coverage_se,
                     ymax = coverage + qt(0.975, n_amp - 1) * coverage_se), position = dodge) +
  theme(legend.position = "none", axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
p_mse <- plot_metric("mse", "MSE") +
  theme(legend.position = "none", axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), strip.background = element_blank(),
        strip.text = element_blank())
p_width <- plot_metric("width", "PI width") +
  labs(x = "Missing predictor in the deployment case") +
  theme(strip.background = element_blank(), strip.text = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1))

p_fev <- p_coverage / p_mse / p_width
if (interactive()) print(p_fev)
ggsave("Figures/fev_example.png", p_fev, height = 6,
       width = max(8.5, 1.5 + 0.55 * nrow(distinct(summary_by_pattern, miss_in, pattern))))
