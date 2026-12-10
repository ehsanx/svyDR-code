# svyDR-code

Reproduction materials for *Cross-fitting for adjusted group comparisons in surveys with one sampled cluster per stratum*. The study uses simulated data and the 2015–2018 National Health and Nutrition Examination Survey (NHANES). The NHANES result is a covariate-standardized prevalence difference. The `svytmle` R package is maintained separately.

## Find the code and results

| Paper item | Code | Saved result |
| --- | --- | --- |
| Figure 1. Fold pairing and segment exchange | [Diagram source](displays/fold-pairing.tex) | Built by the display command below |
| §4, Table 2 and Table S1. Simulation bias, variance, coverage and Monte Carlo uncertainty | [Simulation driver](simulation/arc/main_run.R) · [Summary](simulation/main_run_summary.R) | [Main simulation report](results/main-simulation.txt), Part II for all settings and Part III for the two 60-block baselines |
| §4 and Appendix S1. Fold-dispersion coefficients | [Model diagnostics](simulation/model_diagnostics.R) | [Coefficients for the two fold rules](results/model-diagnostics.txt) |
| §5, Appendix S2 and Table S2. NHANES estimate and sensitivities | [Primary analysis](application/analysis_2015_2018.R) · [Forest sensitivity](application/interaction_sensitivity.R) | [Primary and sensitivity results](results/nhanes.txt) · [Forest results](results/nhanes-random-forest.txt) · [Fold assignments](results/nhanes-folds.rds) |
| Appendix S3, Tables S3 and S4. Segment swapping | [Simulation driver](simulation/masking/run.R) · [Summary](simulation/masking/summarize.R) | [Coverage, variance and paired changes](results/segment-swapping.txt) |
| Supplementary Examples 1–4. Limiting coverage | [Example calculations](theory/appendix_examples.R) | [Coverage values](results/appendix-examples.txt) |
| Supplementary Remark 11 and its proof. Six-value targeting example | [Targeting calculation](theory/check_tmle_step.R), Part B | [Pooled-step bias and bias ratios](results/tmle-step-check.txt), Part B |

Table 1 summarizes the theoretical results. To rebuild the five numerical table bodies and Figure 1, follow the display commands below. The supplementary materials accompanying the paper contain Figures S1 and S2.

Optionally, `sha256sum -c results/SHA256SUMS.txt` (Linux or Git Bash) or `shasum -a 256 -c results/SHA256SUMS.txt` (macOS), run from the repository root, checks that the files in `results/` are exactly as shipped; it does not rerun any calculation.

## Regenerate the displays from saved results

From the repository root, use Python 3 and pdfLaTeX with Latin Modern, TikZ, `standalone`, `amsmath`, `geometry`, and `booktabs`.

```sh
python displays/build_displays.py
```

The script writes five TeX row files, a PDF with one table per page, and the fold-pairing diagram PDF to `output/displays/`. For only the row files, add `--rows-only`. The saved results route uses no R packages or NHANES downloads.

Use `--simulation-report`, `--application-report`, `--forest-report`, and `--masking-report` to build the displays from regenerated reports. By default these arguments point to the saved reports above.

## Regenerate the simulation reports

```sh
mkdir -p output
Rscript --vanilla simulation/main_run_summary.R results/main_run_results.rds > output/main-simulation.txt
Rscript --vanilla simulation/masking/summarize.R > output/segment-swapping.txt
```

These commands read the included numerical aggregates and require only base R. The [main simulation task list](simulation/arc/tasks.tsv) schedules 4,750 population instances with four draws each, for 19,000 samples. Some releases reuse the same draws. Of the 48,000 estimator rows, 1,000 were reconstructed without a separate package fit. The report prints both counts in its opening lines. Part II reports each simulation setting. Part III gives model-centred coverage of 0.9530 and 0.9487 at 60 blocks, with lower score limits of 0.9460 and 0.9413. The main simulation's variance ratios divide mean estimated variance by mean squared error about the specified centre. The segment-swapping ratios use empirical variance across the 400 independently generated populations. The swapping aggregate contains 3,200 rows, with paired results at four swap rates for each of two learners.

Two reported quantities take one more step of arithmetic. A stress-setting bias in Monte Carlo standard deviations divides the model-centre bias by the standard deviation printed beside it in Part II; for stress-A at 60 blocks, 0.00782 / 0.01867 = 0.42. A reduction in mean estimated variance under segment swapping adds the regrouping and refitting columns of the paired changes, which the report prints as negative percentages of the mean intact variance; for the ensemble at 5%, 10% and 20% swapping, 3.595 + 0.207 = 3.8%, 6.058 + 0.548 = 6.6% and 9.803 + 0.592 = 10.4%. These reductions do not come from the variance-ratio column, whose denominator is each release's own empirical variance.

`Rscript --vanilla simulation/model_diagnostics.R` computes the scenario B model centre and the two fold-dispersion coefficients directly from the generating law. The [saved output](results/model-diagnostics.txt) gives 0.01636 for split pairs and 0.00354 for whole pairs.

## Set up R for refitting

The analysis used R 4.5.1 and `svytmle` 0.1.3.9000 from revision `859d5b2b2d48e64bffc6da3eafe39d5db3936458`. The installer pins `survey` 4.4-8, `SuperLearner` 2.0-29, `tmle` 2.1.1, `gam` 1.22-6, `glmnet` 4.1-10, `nnls` 1.6, and `ranger` 0.18.0. Install the usual platform build tools for R source packages if needed.

```sh
Rscript --vanilla install.R
```

The installer uses CRAN and the analysis revision in [`ehsanx/svytmle`](https://github.com/ehsanx/svytmle). Set `SVY_LIB` to choose a library other than `rlib/`.

## Refit the NHANES analyses

The National Center for Health Statistics provides public files and codebooks for the [2015–2016](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2015) and [2017–2018](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2017) cycles. The downloader reads the CDC's XPT files with R's recommended `foreign` package. It stores the original numeric codes in twelve RDS files, named by table (`DEMO`, `SLQ`, `BMX`, `SMQ`, `PAQ`, and `DPQ`) and cycle (`I` and `J`). Each file has one row per `SEQN`. An existing cache in this format can be passed directly to the drivers.

```sh
Rscript --vanilla application/download_nhanes.R
mkdir -p output
Rscript --vanilla application/analysis_2015_2018.R raw-nhanes rlib estimate > output/nhanes.txt
Rscript --vanilla application/interaction_sensitivity.R raw-nhanes rlib estimate > output/nhanes-random-forest.txt
Rscript --vanilla audit/reproduce_primary_contract.R raw-nhanes rlib estimate
```

The reports give the main result, all ten sensitivity analyses, the two availability diagnostics, the variation across fold draws, and the random-forest sensitivity. The base analysis uses 10,393 adults and 30 variance pairs. The prevalence differences in percentage points are +2.80 (SE 1.66, nominal 95% *t* interval −0.60 to +6.20) and +2.56 (SE 1.70, interval −0.91 to +6.02) with the forest. The saved fold file contains the assignments and analysed counts for the 60 released variance units. Obtain participant-level inputs directly from the CDC. The independent refit checks the predictions and the paired standard error. Weighted binomial learner fits can emit a non-integer-successes warning.

`Rscript --vanilla application/check_sld012_derivation.R raw-nhanes` checks the released sleep duration against the rounded elapsed time where both clock times can be read. The [aggregate check](results/sleep-duration-check.txt) also counts released durations with one or both clock times unavailable. The analysis uses the released duration `SLD012`.

## Run the simulations from their generators

`simulation/dgp.R` and `simulation/dgp2.R` define the generating laws, sampling, and variance-unit releases. The task list gives the scenarios, block counts, and population indices. From the repository root with the pinned R library available, run a single sample and one segment-swapping population as follows.

```sh
export SVY_LIB=rlib
Rscript --vanilla simulation/arc/main_run.R one B 60 1001 1
Rscript --vanilla simulation/masking/run.R 1 1 output/masking
```

In PowerShell, set the library with `$env:SVY_LIB = 'rlib'`.

To generate the full main simulation, run `Rscript --vanilla simulation/arc/main_run.R task simulation/arc/tasks.tsv N` for each data row `N` in the task list, starting at 1. The driver saves each replicate under `output/simulation/` by default and skips completed files. Set `SVY_RESULTS` for a different location or `SVY_CORES` for more workers per task on POSIX systems. Once all tasks finish, run `Rscript --vanilla simulation/arc/collect.R simulation/arc/tasks.tsv` and pass its aggregate to `simulation/main_run_summary.R`. The full run is computationally intensive.

For segment swapping, run `Rscript --vanilla simulation/masking/run.R 1 400 output/masking` or split the range into disjoint jobs in that directory. `Rscript --vanilla simulation/masking/summarize.R output/masking` checks completeness, writes the regenerated aggregate there, and prints the numerical report.

## Independent calculation and numerical examples

- [`audit/reproduce_primary_contract.R`](audit/reproduce_primary_contract.R) fits the primary NHANES estimator and checks it against an independent calculation and the archived variance-unit assignments.
- The five base-R scripts in [`theory/`](theory/) check the finite calculations used as examples or illustrations in the technical appendix. `Rscript --vanilla theory/appendix_examples.R` computes the limiting coverage in the four worked examples and compares it with the printed values ([saved output](results/appendix-examples.txt)). `Rscript --vanilla theory/check_tmle_step.R` includes the six-value numerical example in Part B, for shifts from t = 0.8 down to t = 0.001, with the pooled step's bias divided by t² and by the product of the two error norms ([saved output](results/tmle-step-check.txt)). The bias divided by t² is −0.00853 at t = 0.05 and −0.00862 at t = 0.001.
- Optional background: [`results/package-checks.txt`](results/package-checks.txt) records 262 checks of `svytmle` at the analysis revision against the independent reference calculation in [`audit/reference_estimators.R`](audit/reference_estimators.R), on generated survey data. [`audit/validate_contract_alignment.R`](audit/validate_contract_alignment.R) produced it from a local `svytmle` Git clone.

## License

The reproduction code in this repository is available under the [MIT License](LICENSE). The separately distributed `svytmle` package and other dependencies carry their own licenses.
