Hello visitor, 

This is a private repo so you have to be Thom. 

Welcome!

# Prediction intervals with missing data

Simulation code and results for the paper *Prediction interval with missing data: the overconfident side of single imputation*. Prediction intervals after single imputation (SI, `norm.predict`) and multiple imputation (MI) are compared when predictors are missing in the development data (**Dev**), the deployment data (**Depl**) or **Both**.

Everything is in `Code/`; run the scripts with `Code/` as the working directory.

## Code

- `functions 1.R`: functions for the main simulation (5 correlated normal predictors). `gendat()` generates data, `sim()` makes values missing, imputes (SI and MI) and returns the prediction intervals, `pool_spi()` / `pool_mpi()` build the SI and MI intervals.
- `sim.R`: runs the main simulation in parallel and saves the results to `Results/`. Set `run <- "main"` or `run <- "m"` to choose which of the two saved runs it makes.
- `Bionom_code.R`: the same for the binary-predictor experiment (`simbimodal()`: X1 normal, X2 binary and incomplete). Also has `pool_pi()`, which pools with Rubin's rules.
- `sim_binom.R`: runs the binary-predictor simulation.
- `Figures.Rmd`: makes all figures from the saved results.
- `concrete_example.R`: empirical example on the concrete compressive strength data (`Data/Concrete_clean.csv`, Yeh 1998). Makes values missing (MAR), compares SI and MI intervals with 10-fold CV and makes its figure. Uses `functions 1.R` and defines its own amputation and CV functions. Loads `Results/concrete_results_pmm.Rdata` unless `load_results <- FALSE`; `Rscript concrete_example.R norm` uses norm instead of pmm for MI.
- `insurance_example.R`: the same set-up for the healthcare insurance charges data (`Data/insurance.arff`, TabArena version of the Kaggle data), with three categorical predictors (SI imputes them with the most likely category). Set `log_y <- TRUE` to analyse log(charges); the intervals are then back-transformed to USD.
- `quantile_regression.R`: prediction intervals with quantile regression instead of a linear model: on every imputed training set quantile regressions are fitted for a grid of quantile levels, and the predicted quantiles of all imputations together give the interval. Compares single imputation (norm.predict without Y) and multiple imputation (pmm with Y, m = 50) by missingness mask of the test case over 20 replications and saves `Results/quantreg_masks.Rdata` (about 15 minutes on 3 cores).
- `quantile_regression_tuning.R`: tunes the quantile regression method (the quantile-level grid, the number of imputations m and the imputation model) over 7 replications, compared with the linear-model MI mixture and the true conditional distribution (oracle). Loads `Results/quantreg_tuning.Rdata` unless `load_results <- FALSE` (a new run takes about 45 minutes on 7 cores).

## Results (`Code/Results/`)

| File | Contents |
|---|---|
| `run_25_11_2026.Rdata` | Current main run, used by `Figures.Rmd`: 500 replications, Ntrain 100/200/500, R² 0.2/0.5/0.8, ρ 0.25/0.5/0.75, proportion missing 0.35/0.7, m = 10/20/50, missing in Dev/Depl/Both, congenial or not, MAR on X only or on X and Y. MI is pooled as a mixture and with Rubin's rules. **Not in this repository** (782 MB); the file can be shared upon request. |
| `run_26_10_2026.Rdata` | Main run, m = 50, 1000 replications. Ntrain 100/200/500, R² 0.2/0.5/0.7, ρ 0.25/0.5/0.75, proportion missing 0.35/0.7, missing in Dev/Depl/Both, congenial or not, MAR on X only or on X and Y. **Not in this repository** (445 MB, too large for GitHub); the file can be shared upon request. |
| `run_26_10_2026_m.Rdata` | Same set-up with m = 10 and 20 (R² 0.5, ρ 0.5, 70% missing), to check the number of imputations. |
| `run_27_10_2026_binom.Rdata` | Binary predictor, 500 replications. SI imputes X2 with its most likely class (0/1). |
| `run_27_10_2026_binom_prob.Rdata` | As above, but SI imputes X2 with its fitted probability (the current `Bionom_code.R`). |
| `concrete_results_pmm.Rdata` | Concrete example, MI with pmm: one row per test case and method (`cv_res`) for 10 amputed data sets × 10-fold CV in Dev/Depl/Both, plus the summary tables. |
| `insurance_results_pmm.Rdata` | Insurance example, MI with pmm, charges in USD. Same layout as the concrete results. |
| `insurance_results_pmm_log.Rdata` | Insurance example, MI with pmm on log(charges), back-transformed to USD. |
| `quantreg_masks.Rdata` | Quantile regression, SI vs MI (`mask_res`): coverage and width per replication, method and missingness mask of the test case. |
| `quantreg_tuning.Rdata` | Quantile regression tuning (`tuning_res`): coverage, width and interval score per replication, setting and number of missing predictors in the test case. |

Main runs (`out`): one row per replication × number of missing values in the test case (`missing_count`). `single` / `multiple` / `multiple_rubin` are coverage (MI pooled as a mixture or with Rubin's rules; `multiple_rubin` only in `run_25_11_2026.Rdata`), `bias_*` is the MSE of the point prediction (the same for both MI poolings), `piwidth_*` is the mean interval width; `total_*` are the same over all test cases.
Binary runs: `out` has one row per replication, `out_miss` one row per replication × whether X2 is missing (`n_missing`). Columns are named `coverage_*`, `mse_*` and `piwidth_*` for `single`, `multiple` (mixture) and `multiple_rubin`. Runs made with the current `sim_binom.R` also have `redraws` in `out` (how often the data were generated again because all observed X2 values in the training data were of one class) and `errors`, the runs that failed with their error message.

## Figures (`Code/Figures/`)

Unless stated otherwise: R² 0.5, ρ 0.5, 70% missing, m = 50, MAR on X only, SI without Y in the imputation model and MI with Y.

- `main.png`: coverage (top) and MSE of the point predictions (bottom) by place of the missing values and Ntrain.
- `main_2.png`, `main_3.png`: coverage and interval width by the number of missing values in the test case.
- `app_cong.png`: congenial vs non-congenial imputation, both methods.
- `app_mse.png`: MSE of the point predictions.
- `app_r2_rho.png`: coverage by R².
- `app_cov_rho.png`: coverage by ρ.
- `app_cov_R2_vs_rho.png`: coverage by R² × ρ (Ntrain = 500).
- `app_cov_probmiss.png`: 35% vs 70% missing.
- `app_cov_mse_numberimp.png`: coverage and MSE for m = 10, 20, 50.
- `app_cov_m10.png`: coverage by the number of missing values as in `main_2.png`, with m = 10.
- `app_MAR_X_and_Y.png`: missingness depends on X and Y.
- `binom_main.png`: binary predictor, coverage by R² and Ntrain (class run, 70% missing, pooled over ρ).
- `binom_main_width.png`: the same for the prediction interval width.
- `binom_conditional.png`: binary predictor, coverage conditional on whether X2 is missing in the test case, by R² (Depl and Both).
- `binom_m_cov_mse.png`: binary predictor, MI (mixture) coverage and MSE by the number of imputations m and R².
- `binom_class_vs_prob.png`: binary predictor, SI with the most likely class vs the fitted probability: coverage and MSE by R².
- `binom_m.png`, `binom_R2.png`: binary predictor, MI coverage by m and by R².
- `concrete_example_pmm.pdf`: concrete example, coverage and PI width by missing predictor in the test case.
- `insurance_example_pmm.pdf`, `insurance_example_pmm_log.pdf`: the same for the insurance example, on the raw and on the log scale.
- `quantreg_masks.png`: quantile regression, coverage of SI and MI by missingness mask of the test case (no missing predictors first, then ranked by the coverage of SI).
- `quantreg_tuning.png`: quantile regression tuning, coverage by m, by the number of quantile levels, by the number of missing predictors and by the imputation model.
