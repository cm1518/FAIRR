# Asymmetries Everywhere?

**Christian Matthes, University of Notre Dame**

Research draft, December 2026

[Manuscript](asymmetries.pdf) · [Separate title page](title-page.pdf) · [Seminar slides](slides/asymmetries-slides.pdf) · [Monetary policy slides](slides/monetary/monetary.pdf) · [Research notes for the author](research-notes.md)

Would an unanticipated tightening reduce GDP more than an equally large easing raises it? This paper asks the same question of monetary policy, military spending news, productivity and oil supply news. It extends the functional approximation of impulse responses (FAIR) of [Barnichon and Matthes (2018)](https://doi.org/10.1016/j.jmoneco.2018.04.013) to a factor model. The manuscript includes proofs, estimates, a real-time forecast comparison and Monte Carlo evidence. The slides use the same numerical tables and vector figures.

## Reading the results

The **sign gap** adds the responses to a positive and a negative innovation of one standard deviation. If a positive innovation lowers GDP by 0.60 log points and a negative one raises it by 0.20, the gap is −0.40. Half the gap is the change in expected log output under a lottery assigning equal probability to the two innovations, if the responses have a causal interpretation.

| Mean over four measures | GDP, log points | Unemployment, percentage points |
|---|---:|---:|
| Previous year, raw outcomes | −0.88 [−1.45, −0.19] | 0.43 [0.14, 0.67] |
| Following year, raw outcomes | −0.97 [−1.60, −0.33] | 0.55 [0.18, 0.89] |
| Factor FAIR, no lagged controls | −0.94 [−1.63, −0.17] | 0.54 [0.19, 0.86] |
| Factor FAIR, five lagged factors | −0.20 [−0.51, 0.14] | 0.05 [−0.08, 0.19] |
| Paired change from adding the factors | 0.74 [0.17, 1.34] | −0.49 [−0.78, −0.18] |

Brackets give pointwise 95% intervals from 9,999 common calendar block draws. The year includes the shock quarter and three following quarters. The two downturns in 1980–82 and 2007Q4–2009Q2 account for 70% of the GDP adjustment in a regression decomposition. The prior quarter's Survey of Professional Forecasters shows an imprecise −0.45 log point output gap on the available dates and essentially zero from 1992 on. The survey uses its own real-time outcomes.

**What is identified?** Five factors correspond to five structural shocks, including the target. The main estimates use a limited-information projection of one column at a time. Contemporaneous coefficients are free. At positive lags the two branches use three Gaussian functions with common, fixed centers and widths. The other four columns are left unspecified. A separate estimate includes all four observed series jointly on 132 common dates. Neither procedure identifies all five shock histories. A structural interpretation requires restrictions on the signed measure and its absolute value. With measurement error one must also justify the relationship between the observed and latent innovations. The reported monetary and oil instrument exercises yield unbounded confidence sets for the gaps.

**How much could the tests miss?** Adding lagged factors reduces the count of individual intervals excluding zero from 98 to 14 out of 836. No gap survives simultaneous adjustment across the panel. With a true GDP gap of −0.35 for all four shocks, the mean test rejects in 34.6% of simulated panels. A maximum test across the panel rejects in 54.6%. If only the fourth shock has that gap, the corresponding rates are 7.0% and 12.2%. The failure to reject leaves room for economically important asymmetries.

**What about the joint sampler?** The separate likelihood fits call the C++ factor sampler through `FAIRR::factorfair()` with `shock_structure = "square"`. This part of FAIRR does not run Stan. In the Notre Dame CRC Monte Carlo, 77 of 192 simulated fits passed every monitored contrast. The four original U.S. fits each used four chains of 2.4 million sweeps in a smaller two-factor, two-shock system. None of their eight primary annual gaps passed. Their means in the paper illustrate numerical disagreement.

**Did the follow-up runs help?** [Extending the original chains](us_crc/README.md) to 24 million sweeps still gave zero passes. In the [comparison of eight samplers](us_mixing/README.md), parallel tempering with both new local updates brought the four monetary chains into agreement. Both one-year monetary intervals include zero. Fiscal news, technology and oil supply news still fail the checks. The five-factor estimates above remain separate from these follow-up results.

## Files

| Location | Purpose |
|---|---|
| [asymmetries.tex](asymmetries.tex), [sections](sections), [references.bib](references.bib) | Anonymous article, appendices and source references |
| [title-page.tex](title-page.tex) | Author details and the same abstract as the manuscript |
| [Seminar slides](slides/asymmetries-slides.tex) | 21 main slides and 16 linked backup slides, with a navigation page |
| [Monetary policy slides and estimates](slides/monetary/README.md) | Standalone talk with 14 main slides and 10 linked backup slides. The two-factor and five-factor estimates agree that the one-year gaps are uncertain. Their two-year point estimates have opposite signs. |
| [figures](figures), [tables](tables) | Vector graphics, numerical rows and the rendered bibliography |
| [code](code), [Makefile](Makefile) | Data preparation, estimation, tests, simulations and PDF build |
| [results](results) | Estimates, uncertainty, diagnostics and matched replication summaries |
| [us_crc](us_crc/README.md), [us_mixing](us_mixing/README.md) | Length experiment, alternative posterior transitions, temperature calibration and comparisons on the four U.S. panels |
| [data](data) | Checksums and the reduced CRC campaign, excluding raw historical data |
| `cache/` | Ignored local downloads, checkpoints, builds and temporary draws |

The existing repository-level [package build exclusions](../.Rbuildignore) keep this folder and its cache out of R package tarballs.

## Quick start

Run these commands from the **paper** directory of the full repository. The PDFs, numerical results, and typeset exhibits are included. The default Make target rebuilds the three PDFs with Tectonic. A fresh Tectonic installation downloads its TeX bundle on first use. With the bundle cached, pass `TEXFLAGS=--only-cached` to build offline.

```sh
make
make check
make check-pdf
```

`make check` uses base R and `shasum`. It verifies the reduced CRC files, the package's saved posterior checks, the calculations and the Monte Carlo tables. It makes no network calls and launches no estimation. `make check-pdf` compiles the PDFs and uses Python and Poppler to check the layout bounds, page counts, fonts, author metadata, citations and slide navigation.

`make check-samplers` checks the tables from the [extended U.S. chains](us_crc/README.md) and [comparison of posterior samplers](us_mixing/README.md). These follow-up diagnostics concern the two-factor likelihood exercise. The main five-factor estimates remain unchanged.

`make monetary` builds the separate monetary presentation from its own LaTeX files. `make check-monetary` also verifies the figures, table entries and PDF links against the archived monetary results. Both targets work without the raw chains.

To regenerate the exhibits from stored estimates, use `make exhibits` followed by `make check-pdf`. This also requires Ghostscript. To update the bibliography after editing [references.bib](references.bib), use `make references BST=/path/to/econ-aea.bst` from the [econ-bst](https://github.com/ShiroTakeda/econ-bst) distribution. Without `BST` the script asks `kpsewhich` for the style. The normal build uses [the stored bibliography](tables/references.tex). [references.sh](code/references.sh) documents a Tectonic 0.15 workaround for alphabetical sorting.

## Reproduce the estimates

Use a local Python environment with [the pinned packages](requirements.txt). The package installation is only necessary for the four joint likelihood fits and the optional cross-check of the product moment. For those fits install the package at the repository root with its imports and compile-time dependencies from [DESCRIPTION](../DESCRIPTION). Point `R_LIBS_USER` to the library if necessary.

```sh
python3 -m venv cache/venv
cache/venv/bin/python -m pip install -r requirements.txt
make PYTHON=cache/venv/bin/python inputs
make PYTHON=cache/venv/bin/python audit
```

The optional long runs replace their corresponding CSV files. Run them in a fresh checkout if you wish to preserve an exact comparison with the released files.

```sh
make PYTHON=cache/venv/bin/python empirical
make PYTHON=cache/venv/bin/python simulations WORKERS=4
make PYTHON=cache/venv/bin/python posterior
make PYTHON=cache/venv/bin/python audit exhibits check-pdf
```

`make PYTHON=cache/venv/bin/python reproduce WORKERS=4` runs these stages in order. It never submits a job or contacts the cluster. The immutable CRC campaign is a separate input. The empirical stage runs several 9,999-draw block bootstraps. The simulation stage includes the five-shock designs and their own inner bootstraps. The likelihood stage fits one history at a time using four chains on four cores. Allow several hours for a complete local run and a few GB of working space. Only the coverage, power and panel-wide experiments support resuming local batches with `RESUME=yes`. Use that flag only after interruption with identical inputs, source and seeds.

The reference run used R 4.5.1 on macOS arm64, FAIRR 1.0.1.9003 from repository commit `f5f7d59`, posterior 1.8.1, Rcpp 1.1.0, RcppEigen 0.5.0.1.1, Python 3.13.5 for the independent audit, NumPy 2.1.3, openpyxl 3.1.5, Tectonic 0.15.0, Ghostscript 10.07.0 and Poppler 24.09.0. The R scripts set simulation seeds explicitly. Forked workers use replication-specific seeds. Different numerical libraries and compilers can change individual MCMC paths. The diagnostics describe the reference run. A failure of an archived diagnostic check on a new run warrants inspection of the new chains.

## Data and units

[fetch.sh](code/fetch.sh) retrieves six public files directly from their providers. The [source hashes](data/inputs.sha256) pin the main three downloads. The Philadelphia workbooks can append new dates. The script checks their [original checksums](data/philadelphia-vintages.sha256) and requires an exact [digest of the analysis window](data/realtime.sha256). If historical cells change, recover the specified vintage. The script will not silently replace the published sample. The original providers' terms apply to the source files.

* [FRED-QD](https://www.stlouisfed.org/research/economists/mccracken/fred-databases), October 2026 vintage. Apply the supplied transformation codes before selecting 1960Q1–2019Q4. Of 245 series, 209 have complete transformed histories for the 240 dates and 101 of those are flagged for extraction. GDP and unemployment are excluded from the 101. [Inventory](results/inventory.csv)
* [Jonathan J. Adams, Macro Structural Shocks](https://github.com/jonathanjadams/structuralshocks/tree/968f235acabaf461e1654bb03146e39004f1d564), harmonized workbook v04.10. See also [Adams and Barrett](https://doi.org/10.5089/9798229015233.001) and [Adams and Matthes](https://doi.org/10.18651/RWP2026-2). [Coverage and support](results/support.csv)
* [Känzig's oil supply news data](https://github.com/dkaenzig/oilsupplynews/tree/3496b6e848ba760d4be25289fc68c1e989998790), June 2023 release. The reader compares all 582 monthly recovered shocks against the Adams file before extracting the separate OPEC surprise.
* [Philadelphia Fed survey medians](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/median-forecasts), November 16, 2026. Match the survey of quarter `t−1` to innovations in `t`. Compare current-quarter and four-quarter-ahead median levels. Real GNP precedes real GDP in 1992. The [output](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/routput) and [unemployment](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/ruc) vintage files supply both endpoints in the same vintage, `t+4`. Five incomplete forecasts and one missing vintage outcome are excluded. [Real-time results](results/realtime.csv)

| Target | Workbook field | Quarterly construction | Usable origins |
|---|---|---|---:|
| Monetary policy | `money_romerromer` | Sum of three monthly narrative innovations, positive for a tightening | 155 |
| Fiscal news | `govs_ramey_news` | Military spending revision as a percentage of lagged annualized nominal GDP | 212 |
| Technology | `tech_fernald` | Residual of utilization-adjusted TFP growth on a constant and four own lags | 228 |
| Oil news | `oil_kanzig21` | Sum of three monthly recovered news shocks, positive for adverse supply news | 172 |

Each innovation is divided by its own sample standard deviation without subtracting its mean. Reported zeros keep their economic meaning. A missing month makes the quarterly sum missing. The main projection requires four quarters of prior panel data and eight subsequent quarters. The dated survey calculation has its own matched sample.

## Replication map

| Question | Main code | Starting point in the results |
|---|---|---|
| Which series enter? | [read_workbook.py](code/read_workbook.py), [panel.R](code/panel.R) | [Inventory](results/inventory.csv), [support](results/support.csv) |
| How are responses formed? | [projection.R](code/projection.R), [conditional.R](code/conditional.R) | [Paths](results/lagged_paths.csv), [209 series](results/lagged_panel.csv), [joint tests](results/lagged_tests.csv) |
| What precedes the shock? | [event.R](code/event.R), [timing.R](code/timing.R), [read_realtime.py](code/read_realtime.py), [realtime.R](code/realtime.R) | [Before and after](results/event.csv), [paired changes](results/timing.csv), [survey](results/realtime.csv) |
| Which states, dates and restrictions matter? | [accounting.R](code/accounting.R), [variation.R](code/variation.R), [joint.R](code/joint.R), [check_designs.R](code/check_designs.R), [unpooled.R](code/unpooled.R), [holdout.R](code/holdout.R) | [Episodes](results/variation.csv), [common sample](results/joint.csv), [checks](results/robustness.csv), [held-out dates](results/holdout.csv) |
| What does a noisy reading identify? | [measurements.R](code/measurements.R), [oil.R](code/oil.R), [weak_iv.R](code/weak_iv.R) | [Monetary pairs](results/pairs.csv), [oil tests](results/weak_iv.csv) |
| What changes with distributed lags? | [bootstrap.R](code/bootstrap.R), [sensitivity.R](code/sensitivity.R) | [Alternative estimates](results/distributed) |
| When is there bias or low power? | [experiment.R](code/experiment.R), [coverage.R](code/coverage.R), [power.R](code/power.R), [wide.R](code/wide.R) | [Volatility](results/volatility_mc.csv), [coverage](results/coverage_mc.csv), [power](results/power_mc.csv), [wide tests](results/wide_mc.csv) |
| Do the chains agree? | [posterior.R](code/posterior.R), [extract.R](code/extract.R) | [Four monetary chains](results/posterior_monetary_observed_2400000.csv), [orientation](results/orientation_monetary_observed_2400000.csv), analogous files for the other three measures |

## Verification and CRC evidence

The production array **1943242** and reducer **1943243** returned all 192 four-chain fits. [Complete results](data/crc/tables/RESULTS.md) · [Matched comparisons](data/crc/tables/paired.csv) · [Recovery](data/crc/tables/recovery.csv) · [Design and job scripts](../validation/square_crc) · [Small-model posterior checks](../validation/factor_fair/square)

The large-panel comparison uses 245 series, 271 quarters, two factors and two shocks. Six independent innovations-and-errors draws are reused across the 32 cells. All 192 fits enter the denominators. Passing every monitored contrast requires rank-normalized split R-hat below 1.01 and both bulk and tail effective sample sizes of at least 400. The baseline passes 20 of 48 fits, adding the column proposal gives 20, adding transport gives 19, and adding both gives 18. The six replications cannot establish a precise ranking. With the target observed, 51 of 96 pass, compared with 26 of 96 for two weak readings. The [completion receipt](data/crc/completion.tsv), [hash list](data/crc/tables.sha256) and reduced R objects are included. The latter contain simulated summaries and integrity records.

[verify.R](code/verify.R) recomputes reported comparisons from the stored numbers. [check_methods.R](code/check_methods.R) tests transformations, signs, dates, conditional regressions, rotations, the two sampling designs, instrument calculations and holdouts. [audit_estimates.py](code/audit_estimates.py) independently reads the FRED and Adams files, uses a singular value decomposition and residualized magnitudes, and checks 1,672 one-year gaps plus 16 timing coefficients. The Python readers process workbooks in read-only mode with work proportional to the number of cells. The audit stores a date-by-series matrix and uses a thin decomposition of the 240 by 101 extraction panel. No notebooks or remote compute are required for the audit.

To check the build after a change, rerun the affected stage, then `make audit exhibits check-pdf` in an environment with the dependencies above. Inspect the rendered pages as well as the numerical checks. The PDF checker verifies cited keys, embedded fonts, links to backup slides, metadata, bounding boxes and abstract length.
