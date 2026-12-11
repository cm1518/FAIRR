# Recovery of a delayed observed shock

The experiment asks whether estimating the contemporaneous impact separately recovers an immediate response of zero when the shock produces a large response three quarters later. Each of 24 independent panels is fit twice. The legacy estimator ties the target impact to the Gaussian curve. The recursive estimator learns a separate impact for each shock sign. Both models estimate all lagged responses, both background impacts, loadings, measurement variances and latent background shocks.

## What the 24 matched panels show

With the true target impact equal to zero, the free model’s 95% interval covered zero in **23 of 24 datasets for each shock sign**. The legacy interval covered zero in **0 of 24** for a +1 shock and **4 of 24** for a −1 shock. All 48 long fits returned. The table uses the 120,000-sweep runs with four chains per fit.

| Unit shock | Model | Impact bias | Impact RMSE | Intervals covering zero | Fits meeting impact mixing checks |
|---|---|---:|---:|---:|---:|
| +1 | Legacy | +0.332 | 0.338 | 0/24 | 23/24 |
| +1 | Free | +0.008 | 0.127 | 23/24 | 24/24 |
| −1 | Legacy | −0.089 | 0.108 | 4/24 | 21/24 |
| −1 | Free | +0.055 | 0.132 | 23/24 | 24/24 |

The paired change in impact RMSE was **−0.211** (Monte Carlo standard error 0.020) for a +1 shock and **+0.023** (0.022) for a −1 shock. At horizon 3, where the true positive-minus-negative slope contrast was 0.85, the free model’s bias was −0.035 and its RMSE was 0.171. The legacy model’s bias was +0.092 and its RMSE was 0.193. Both 90% intervals covered the true contrast in 22/24 datasets. The contrast passed the mixing thresholds in 22/24 free fits and 18/24 legacy fits. [Long-run summaries and Monte Carlo uncertainty](long/summary.csv) · [Paired differences](long/paired_changes.csv) · [Replication-level estimates](long/replications.csv) · [Short-chain calibration](results/summary.csv)

## Design

Each panel has 144 dates, four indicators, an observed standard-normal target, one latent factor and one independent standard-normal background innovation. The first indicator anchors the factor with a unit loading. Other loadings are 0.80, −0.60 and 0.45. Series-specific measurement error standard deviations are 0.45, 0.60, 0.60 and 0.55. We score the anchor, so the response is in the factor's units. The likelihood uses 139 dates and five presample shocks on each path.

The true target slope is zero on impact for both signs. At horizons 1 through 5, both signed slopes have Gaussian center 3 and width 2.3. Their amplitudes are 1.30 for positive shocks and 0.45 for negative shocks. At horizon three, a +1 shock therefore moves the anchor by +1.30 and a −1 shock moves it by −0.45. The asymmetry contrast is the difference of *signed slopes*, equivalently the sum of the two unit responses. Its true value is zero on impact and 0.85 at horizon three. The centered background innovation has impact slopes 0.65 and 0.85 and weaker Gaussian lags. Both estimators use their default priors. The recursive estimator estimates the target impacts freely.

Under the tied model, a nonzero amplitude and a positive finite width imply a nonzero Gaussian ordinate at horizon zero. The estimator can lower that ordinate by changing the width, center or amplitude. Each adjustment also changes the fit at later horizons. Estimating the impact separately allows both features of this design to hold exactly.

The estimators receive exactly the same panel and target in each replication. Dataset seeds are 813200 plus the replication index. Each estimator has a distinct block of four consecutive chain seeds. The tables use all returned fits. The first chain schedule used 16,000 sweeps, including 6,000 warmup, retaining every tenth draw. At horizon three, at most 4 of the 24 fits for each estimator and estimand had split R-hat below 1.01 and both bulk and tail ESS at least 400. This triggered a second schedule on **all 24** original panels with the same chain seeds, 120,000 sweeps, 40,000 warmup and thinning by 40. This comparison studies a small panel with an observed target. The separate CRC campaign studies 245 indicators, two factors, dense impacts and proxy measurement error. [Short-schedule diagnostics](results/summary.csv) · [CRC design](../../impact_crc/design.R)

## Statistical reporting

Bias averages each dataset's posterior mean minus its true response. RMSE uses the same posterior means. Unit-effect coverage uses pointwise 95% equal-tailed intervals. The contrast uses the package's pointwise 90% interval. Monte Carlo standard errors for means use independent datasets. RMSE standard errors use the delete-one-dataset jackknife. Coverage uncertainty is the exact 95% binomial interval. Each paired change takes the recursive estimate minus the legacy estimate on the same dataset. We evaluate split R-hat and both ESS thresholds separately for each response and horizon.

## Reproduce

Run from the repository root with this version of FAIRR installed. Choose fresh output directories for a new build.

```sh
Rscript --vanilla validation/factor_fair/impact_recovery/run.R /tmp/impact-short 6
Rscript --vanilla validation/factor_fair/impact_recovery/long.R /tmp/impact-long 6
```

The third argument optionally identifies the package source tree used to build the installed library. The runner records code and binary hashes, the build's package and R versions, dataset and chain seeds, failures, and a hash for each completed pair's checkpoint. An interrupted run resumes in its original directory when its configuration and fingerprints match. Each checkpoint covers one dataset and both fits. The replication CSVs contain all estimates, interval endpoints and diagnostics needed to reconstruct the summary tables. Raw posterior draws are released after scoring each fit.

To rebuild the aggregate tables from the archived scores alone, run the following command.

```sh
Rscript --vanilla validation/factor_fair/impact_recovery/summarize.R validation/factor_fair/impact_recovery/long
```
