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

## Results (`Code/Results/`)

| File | Contents |
|---|---|
| `run_26_10_2026.Rdata` | Main run, m = 50, 1000 replications. Ntrain 100/200/500, R² 0.2/0.5/0.7, ρ 0.25/0.5/0.75, proportion missing 0.35/0.7, missing in Dev/Depl/Both, congenial or not, MAR on X only or on X and Y. **Not in this repository** (445 MB, too large for GitHub); the file can be shared upon request. |
| `run_26_10_2026_m.Rdata` | Same set-up with m = 10 and 20 (R² 0.5, ρ 0.5, 70% missing), to check the number of imputations. |
| `run_27_10_2026_binom.Rdata` | Binary predictor, 500 replications. SI imputes X2 with its most likely class (0/1). |
| `run_27_10_2026_binom_prob.Rdata` | As above, but SI imputes X2 with its fitted probability (the current `Bionom_code.R`). |

Main runs (`out`): one row per replication × number of missing values in the test case (`missing_count`). `single` / `multiple` are coverage, `bias_*` is the MSE of the point prediction, `piwidth_*` is the mean interval width; `total_*` are the same over all test cases.
Binary runs: `out` has one row per replication, `out_miss` one row per replication × whether X2 is missing (`n_missing`). Columns are named `coverage_*`, `mse_*` and `piwidth_*` for `single`, `multiple` (mixture) and `multiple_rubin`.

## Figures (`Code/Figures/`)

Unless stated otherwise: R² 0.5, ρ 0.5, 70% missing, m = 50, MAR on X only, SI without Y in the imputation model and MI with Y.

- `main.png`: coverage by place of the missing values and Ntrain.
- `main_2.png`, `main_3.png`: coverage and interval width by the number of missing values in the test case.
- `app_cong.png`: congenial vs non-congenial imputation, both methods.
- `app_mse.png`: MSE of the point predictions.
- `app_r2_rho.png`: coverage by R².
- `app_cov_rho.png`: coverage by ρ.
- `app_cov_R2_vs_rho.png`: coverage by R² × ρ (Ntrain = 500).
- `app_cov_probmiss.png`: 35% vs 70% missing.
- `app_cov_mse_numberimp.png`: coverage and MSE for m = 10, 20, 50.
- `app_MAR_X_and_Y.png`: missingness depends on X and Y.
- `binom_main.png`: binary predictor, coverage (R² 0.9, class run).
- `binom_m.png`, `binom_R2.png`: binary predictor, MI coverage by m and by R².
