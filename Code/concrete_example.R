# Concrete example: 95% prediction intervals for concrete compressive strength
# when predictors are missing. Single imputation (SI) is compared with multiple
# imputation pooled as a mixture (MI) and with the model fitted before
# amputation ("Complete data").

source("functions 1.R") # predfunc(), pool_spi(), pool_mpi()
library(dplyr)
library(ggplot2)
library(patchwork)

## Settings
n_amp <- 10          # number of amputed data sets
prop_miss <- 0.5     # proportion of incomplete rows
k <- 10              # number of CV folds
m <- 50              # number of imputations
# MI method, pmm unless given on the command line: Rscript concrete_example.R norm
args <- commandArgs(trailingOnly = TRUE)
mi_method <- if (length(args) > 0) args[1] else "pmm"
mi_maxit <- 10       # number of iterations for MI
# missing values in the training data ("train", Dev), the test data ("test", Depl) or both
miss_in <- c("train", "test", "both")
n_cores <- max(1, parallel::detectCores() - 2)
# load the saved results instead of running the CV again
load_results <- TRUE

## Functions

# per row: the name of the missing column or "complete" (the number of
# missing values if any row has more than one)
get_missing_pattern <- function(x) {
  na_mat <- is.na(x)
  if (any(rowSums(na_mat) > 1)) {
    rowSums(na_mat)
  } else {
    apply(na_mat, 1, function(r) if (any(r)) names(r)[r] else "complete")
  }
}

# MAR amputation: a proportion prop of the rows gets one predictor missing;
# Y is never missing and gets weight 0
ampute_single_mar <- function(df, prop = 0.5, seed = 1) {
  x_cols <- setdiff(names(df), "Y")
  patterns <- matrix(1, nrow = length(x_cols), ncol = ncol(df),
                     dimnames = list(NULL, names(df)))
  patterns[cbind(seq_along(x_cols), match(x_cols, names(df)))] <- 0
  weights <- patterns
  weights[, "Y"] <- 0

  set.seed(seed)
  amp <- mice::ampute(df, prop = prop, patterns = patterns, weights = weights,
                      mech = "MAR")$amp
  df[is.na(amp)] <- NA
  df
}

# SI, MI and complete-data PIs for the test rows
predict_helper <- function(train, test, train_full, test_full,
                           m = 50, mi_method = "pmm", mi_maxit = 10) {
  train$set <- "train"
  test$set <- "test"
  missing_count <- get_missing_pattern(test)

  # Y of the test rows is unknown at imputation time
  test_imp <- test
  test_imp$Y <- NA
  miss <- rbind(train, test_imp)

  # set is not a predictor; SI leaves Y out of the imputation model
  predmat <- mice::make.predictorMatrix(miss)
  predmat[, "set"] <- 0
  predmat_si <- predmat
  predmat_si[, "Y"] <- 0

  meth <- mice::make.method(miss)
  meth_si <- meth
  meth_si[meth != ""] <- "norm.predict"
  meth_mi <- meth
  meth_mi[meth != ""] <- mi_method

  # the imputation models are fitted on the training rows only
  imp1 <- mice::mice(miss, m = 1, maxit = 10, method = meth_si,
                     predictorMatrix = predmat_si, print = FALSE,
                     ignore = miss$set == "test")
  impm <- mice::mice(miss, m = m, maxit = mi_maxit, method = meth_mi,
                     predictorMatrix = predmat, print = FALSE,
                     ignore = miss$set == "test")

  list(
    true = test$Y,
    single_pi = pool_spi(imp1),
    multiple_pi = pool_mpi(impm),
    complete_pi = predict(lm(Y ~ ., train_full), newdata = test_full,
                          interval = "prediction"),
    missing_count = missing_count
  )
}

# one row per method x test case
tidy_predict_result <- function(res, fold = NA) {
  to_df <- \(mat, method) {
    data.frame(
      fold = fold,
      method = method,
      missing_count = as.character(res$missing_count),
      true = res$true,
      fit = mat[, 1],
      lwr = mat[, 2],
      upr = mat[, 3]
    )
  }
  out <- rbind(
    to_df(res$single_pi, "SI"),
    to_df(res$multiple_pi, "MI"),
    to_df(res$complete_pi, "Complete data")
  )
  out$sq_error <- (out$true - out$fit)^2
  out$covered <- out$true >= out$lwr & out$true <= out$upr
  out$width <- out$upr - out$lwr
  out
}

# k-fold CV of predict_helper(), folds stratified by missingness pattern;
# miss_in: keep the missing values in train and test ("both"), only in train
# ("train") or only in test ("test"), the other part comes from df_full
cv_predict_helper <- function(df, df_full, k = 10, repeats = 1, m = 50, seed = 1,
                              miss_in = c("both", "train", "test"), ...) {
  miss_in <- match.arg(miss_in)
  set.seed(seed)
  pattern <- get_missing_pattern(df)

  results <- lapply(seq_len(repeats), function(rep) {
    folds <- caret::createFolds(as.factor(pattern), k = k, list = TRUE)
    fold_results <- lapply(seq_along(folds), function(i) {
      test <- if (miss_in == "train") df_full[folds[[i]], ] else df[folds[[i]], ]
      train <- if (miss_in == "test") df_full[-folds[[i]], ] else df[-folds[[i]], ]
      res <- predict_helper(train, test, m = m, ...,
                            train_full = df_full[-folds[[i]], ],
                            test_full = df_full[folds[[i]], ])
      tidy_predict_result(res, fold = paste0("rep", rep, "_fold", i))
    })
    do.call(rbind, fold_results)
  })

  do.call(rbind, results)
}

## Data
df_full <- read.csv("Data/Concrete_clean.csv")
names(df_full) <- c("cement", "slag", "fly_ash", "water", "superplasticizer",
                    "coarse_agg", "fine_agg", "age", "Y")

# strength is roughly linear in log(age)
df_full$age <- log(df_full$age)

## Predictors ordered by the size of their standardized coefficient
x_cols <- setdiff(names(df_full), "Y")
fit_full <- lm(Y ~ ., df_full)
coef_size <- sort(abs(coef(fit_full)[x_cols]) * sapply(df_full[x_cols], sd),
                  decreasing = TRUE)
pattern_order <- c("complete", names(coef_size))

## Cross-validation
results_file <- sprintf("Results/concrete_results_%s.Rdata", mi_method)
run_cv <- !(load_results && file.exists(results_file))

if (run_cv) {
  # one job per amputed data set x scenario
  jobs <- expand.grid(amputation = seq_len(n_amp), miss_in = miss_in,
                      stringsAsFactors = FALSE)

  run_job <- function(j) {
    a <- jobs$amputation[j]
    df <- ampute_single_mar(df_full, prop = prop_miss, seed = a)
    cv_predict_helper(df, df_full = df_full, k = k, repeats = 1, m = m, seed = a,
                      miss_in = jobs$miss_in[j], mi_method = mi_method, mi_maxit = mi_maxit) %>%
      mutate(miss_in = jobs$miss_in[j], amputation = a, fold = paste0("amp", a, "_", fold))
  }

  res <- parallel::mclapply(seq_len(nrow(jobs)), run_job,
                            mc.cores = n_cores, mc.preschedule = FALSE)
  failed <- Filter(\(x) inherits(x, "try-error"), res)
  if (length(failed) > 0) stop(failed[[1]])
  cv_res <- bind_rows(res)
} else {
  # only use saved results that were made with the current settings
  saved <- new.env()
  load(results_file, envir = saved)
  settings <- c("n_amp", "prop_miss", "k", "m", "mi_method", "mi_maxit", "miss_in")
  changed <- settings[!mapply(identical, mget(settings), mget(settings, envir = saved))]
  if (length(changed) > 0) {
    stop("The saved results in ", results_file, " were made with other values for ",
         paste(changed, collapse = ", "), "; set load_results <- FALSE to run the CV again")
  }
  cv_res <- saved$cv_res
  message("Loaded the results of an earlier run from ", results_file)
}

## Summaries
summarise_metrics <- function(data) {
  summarise(data,
    n = n(),
    mse = mean(sq_error),
    coverage = mean(covered),
    coverage_se = sqrt(coverage * (1 - coverage) / n),
    width = mean(width),
    .groups = "drop"
  )
}

summary_by_pattern <- cv_res %>%
  group_by(miss_in, missing_count, method) %>%
  summarise_metrics() %>%
  arrange(miss_in, factor(missing_count, levels = pattern_order), method)

summary_overall <- cv_res %>%
  mutate(rows = ifelse(missing_count == "complete", "complete", "incomplete")) %>%
  group_by(miss_in, rows, method) %>%
  summarise_metrics()

print(as.data.frame(summary_by_pattern), digits = 3)
print(as.data.frame(summary_overall), digits = 3)

## Figures
method_labels <- c(`Complete data` = "Complete data (no missings)",
                   SI = "Single imputation",
                   MI = "Multiple (mixture)")
method_cols <- setNames(c("grey55", "yellow2", "#007"), method_labels)
miss_labels <- c(train = "Dev", test = "Depl", both = "Both")
pattern_labels <- setNames(ifelse(pattern_order == "complete", "none", pattern_order),
                           pattern_order)

plot_dat <- summary_by_pattern %>%
  mutate(method = factor(method_labels[method], levels = method_labels),
         pattern = factor(pattern_labels[missing_count], levels = pattern_labels),
         miss_in = factor(miss_labels[miss_in], levels = miss_labels))

dodge <- position_dodge(width = 0.6)
plot_metric <- function(y, ylab) {
  ggplot(plot_dat, aes(x = pattern, y = .data[[y]], colour = method, shape = method)) +
    geom_point(size = 2, position = dodge) +
    facet_grid(. ~ miss_in, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = method_cols) +
    labs(x = NULL, y = ylab, colour = NULL, shape = NULL) +
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom",
          legend.text = element_text(size = rel(1)),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}

p_coverage <- plot_metric("coverage", "Coverage of the 95% PI") +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(ymin = coverage - 1.96 * coverage_se,
                     ymax = coverage + 1.96 * coverage_se), position = dodge) +
  theme(legend.position = "none",
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_width <- plot_metric("width", "PI width") +
  labs(x = "Missing predictor in the test case") +
  theme(strip.background = element_blank(), strip.text = element_blank())

p_concrete <- p_coverage / p_width

if (interactive()) print(p_concrete)

## Save
if (run_cv) {
  save(cv_res, summary_by_pattern, summary_overall, coef_size,
       n_amp, prop_miss, k, m, mi_method, mi_maxit, miss_in,
       file = results_file)
}
ggsave(sprintf("Figures/concrete_example_%s.pdf", mi_method), p_concrete, height = 7,
       width = 1.5 + 0.55 * nrow(distinct(plot_dat, miss_in, pattern)))

## Description of the empirical example
#
# Data
# The concrete compressive strength data (Yeh, 1998; UCI Machine Learning
# Repository) contain 1030 concrete mixtures, whose strength was measured in
# the laboratory. The outcome is the compressive strength (MPa). The eight
# predictors are the amounts of cement, blast furnace slag, fly ash, water,
# superplasticizer, coarse aggregate and fine aggregate (kg per m3 mixture)
# and the age of the concrete (1 to 365 days). Slag, fly ash and
# superplasticizer are zero in 45%, 55% and 37% of the mixtures, and age takes
# 14 distinct values. The data have no missing values. Age is log-transformed,
# because strength increases roughly linearly in log(age): the linear model
# then explains 82% instead of 62% of the variance.
#
# Amputation
# Missing values are induced with mice::ampute (Schouten et al., 2018). Half
# of the rows (prop = 0.5) get exactly one predictor missing: there are eight
# patterns, one per predictor, each assigned to an equal share of the
# incomplete rows. The missingness is MAR: within a pattern, the probability
# that a row is amputed increases with the sum of the other seven
# (standardized) predictors, all with weight 1 (type "RIGHT"). The outcome is
# never amputed and has weight 0, so the missingness does not depend on Y and
# stays ignorable for a new case whose Y is unknown. The amputation is
# repeated n_amp = 10 times (seeds 1 to 10).
#
# Scenarios
# The missing values are kept in the training data only (Dev), in the test
# data only (Depl), or in both (Both); the other part is taken from the data
# before amputation. All scenarios use the same amputed data sets and folds.
#
# Cross-validation
# Each amputed data set is split into 10 folds, stratified by missingness
# pattern; the folds are the same for all scenarios and methods. For each
# fold, the outcome of the test cases is set to missing, and the training and
# test rows are imputed together, with the imputation models estimated on the
# training rows only (mice argument ignore), so that the test cases are
# imputed as new cases would be.
#
# Single imputation (SI)
# Regression imputation (norm.predict, m = 1, maxit = 10), with the outcome
# left out of the imputation model. A linear model of strength on the eight
# predictors is fitted to the completed training data, and the test cases get
# the usual t-based 95% prediction interval of that model.
#
# Multiple imputation (MI)
# Predictive mean matching (pmm, 5 donors, m = 50, maxit = 10), with the
# outcome in the imputation model. The same linear model is fitted to each of
# the m completed training data sets. For a test case, every imputed data set
# gives a predictive t distribution (residual degrees of freedom) located at
# the predicted value, with scale sigma * sqrt(1 + x'(X'X)^-1 x). The m
# distributions are pooled as an equal-weight mixture: the 95% PI runs from
# its 2.5% to its 97.5% quantile (found by bisection), and the point
# prediction is the mean of the m predicted values. The settings were chosen
# in a tuning run (5 amputed data sets, missing values in both): pmm gave
# narrower intervals than norm with similar or better coverage for every m
# and maxit, m = 10 imputations were too few (coverage 0.938), m = 50 and
# m = 100 gave the same results, and maxit (5, 10 or 20) made no difference.
#
# Reference
# Complete data: the same linear model fitted to the training data before
# amputation and applied to the test data before amputation, i.e. the PI that
# would be obtained without missing values.
#
# Evaluation
# For each test case: coverage of the 95% PI, its width and the squared error
# of the point prediction. These are averaged per scenario and per missing
# predictor of the test case, with a binomial standard error for the
# coverage. The missing predictors are ordered by the absolute size of their
# standardized coefficient in the linear model on the complete data.
#
# References
# Schouten, R. M., Lugtig, P., & Vink, G. (2018). Generating missing values
#   for simulation purposes: a multivariate amputation procedure. Journal of
#   Statistical Computation and Simulation, 88(15), 2909-2930.
# Yeh, I.-C. (1998). Modeling of strength of high performance concrete using
#   artificial neural networks. Cement and Concrete Research, 28(12),
#   1797-1808.
