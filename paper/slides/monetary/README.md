# Do monetary tightenings and easings offset each other?

[Presentation](monetary.pdf) · [Beamer source](monetary.tex) · [Appendix](appendix.tex) · [Estimates](results/responses.csv) · [Joint bands](results/joint_bands.csv)

The 14 main slides present the U.S. monetary results. The 10 linked backup slides cover the impact condition, priors, sampler, diagnostics, signed responses, joint uncertainty, other indicators, five-factor projection, noisy readings and sources. The talk uses the follow-up [sampler comparison](../../us_mixing/README.md). The [original seminar slides](../asymmetries-slides.pdf) cover the broader paper.

## What the responses measure

I compare a tightening and an easing of one standard deviation each, relative to no shock. Their **sign gap** is the sum of the two responses. A negative shock of size one contributes the negative of its slope. Equal and opposite responses produce a gap of zero.

| Common outcome | End of year one | End of year two |
|---|---:|---:|
| Real GDP, log points | 0.091 [−0.064, 0.217] | 0.591 [0.307, 0.829] |
| Unemployment rate, percentage points | −0.059 [−0.147, 0.048] | −0.387 [−0.557, −0.176] |

Entries are posterior means and pointwise central 95% credible intervals for the gaps under the two-factor model. Year one ends at horizon 3 and year two at horizon 7. I compute the sum within each draw before taking quantiles. The prespecified one-year intervals both include zero.

**The longer horizons are exploratory.** In the two-factor model, GDP rises after a tightening. A joint 95% posterior band for the two gap paths includes zero at horizons 0 through 4 and excludes zero at horizons 5 through 8. The [five-factor projection with lagged controls](../../results/lagged_paths.csv) gives two-year point estimates of −1.26 for GDP and 0.54 for unemployment, with pointwise 95% bootstrap intervals of [−2.87, 0.86] and [−0.26, 1.25]. Several assumptions change together. The sign of the late gap is sensitive to the specification.

## Data and identification

- The [narrative series](results/narrative.csv) uses the [Romer and Romer (2004)](https://doi.org/10.1257/0002828042002651) measure extended by Wieland, distributed with [Ramey (2016)](https://doi.org/10.1016/bs.hesmac.2016.03.003) and collected by [Jonathan Adams](https://github.com/jonathanjadams/structuralshocks/tree/968f235acabaf461e1654bb03146e39004f1d564). I divide quarterly sums by their standard deviation of 58.81 basis points without subtracting the mean. A positive innovation is a tightening. The model treats the series as measured exactly.
- The sample runs from 1969Q2 to 2007Q4. Eight quarters supply initial histories, leaving 147 likelihood dates. I standardize the 209 balanced FRED-QD series over the 155 quarters. Real GDP growth and the change in quarterly PCE inflation anchor the factors. Both retain measurement error.
- The first structural shock is observed. The second is independent standard normal and has positive slopes on the inflation factor on both branches at impact. The two impact matrices have eight separately estimated entries. All four ways to choose one signed column per shock must have determinants of the same nonzero sign. Each factor, shock and sign has one Gaussian curve at lags 1 through 8. The common GDP growth response to a given sign therefore cannot change sign over these lags in a given draw.
- The [projection](../../code/conditional.R) uses five principal components of 101 series, 155 shock dates and three Gaussian functions at positive lags. [Predetermined controls](../../results/predictability.csv) can matter because the magnitude of a surprise can depend on prior economic conditions. The separate [two-reading exercise](../../results/pairs.csv) allows for measurement error. With lagged factors as controls, the 95% confidence sets for both one-year gaps cover the entire real line for each pair.

## What went into the slides

The main fit uses the `tempered` sampler, which combines the elliptical impact draw, coupled response proposals and 96 inverse temperatures. The `full` check adds shock windows and joint moves of the latent history and its response column. Each uses four chains, with 1.2 million warmup sweeps followed by 1.2 million sweeps and thinning by 1,000. I use the 4,800 retained posterior draws for each method separately. No heated states enter the estimates.

[extract.R](extract.R) reconstructs the positive and negative paths from the impacts, lag coefficients, loadings and sample scales. It checks the results against [the original response calculation](../../code/extract.R) and the archived annual traces. The response file covers 11 saved loadings, nine horizons and four statistics per method. The column `slope` is half the difference between the responses to +1 and −1. GDP and other log series are in 100 times log changes. Rate series are in percentage points. Cumulating PCE's second log differences once yields the response of quarterly inflation.

For each draw, the joint band uses the maximum absolute standardized departure from the posterior mean over the 18 GDP and unemployment gaps. Its empirical 95th percentile is 2.563 for the main fit. The pointwise intervals for individual branches and additional outcomes have no simultaneous coverage claim. Every reported posterior path passes the diagnostic thresholds of split R-hat below 1.01 and at least 400 bulk and tail effective draws.

## Reproduce the deck

The PDF can be presented directly. To edit a detached copy, keep `monetary.tex`, `appendix.tex`, `numbers.tex` and the `figures/` directory together and run `tectonic monetary.tex` in that folder. All figures are vector graphics.

Run these commands from the **repository root** to rebuild and verify using the saved summaries.

```sh
make -C paper monetary
make -C paper check-monetary
```

Tectonic 0.15.0 built this copy. Once its bundle is available, set `TEXFLAGS=--only-cached` to compile offline. The checks use base R, Python 3 and Poppler. [exhibits.R](exhibits.R) checks the generated figures and numerical rows against the saved results. [The PDF checker](../../code/check_pdf.py) reads the rendered text and links, checks the table values, tests the destinations and verifies page bounds and embedded fonts. These checks are deterministic and scale with the size of the summary files and PDF.

To reconstruct the results from the original CRC draws, use the [paper's input setup](../../README.md#reproduce-the-estimates), R with `posterior` (tested with 1.8.1), and authorized access to the archived job. The collector reads tasks 1–4 and 17–20 of job 1947132. It checks [all 96 draw files](draws.sha256) and each chain's diagnostic manifest. It submits no jobs.

```sh
bash paper/slides/monetary/collect.sh
cd paper
Rscript --vanilla slides/monetary/extract.R
make monetary-exhibits check-monetary
```

To compare fresh output without overwriting the saved summaries, supply an output directory to `extract.R`, for example `Rscript --vanilla slides/monetary/extract.R cache/monetary-review/fresh`. The raw draws and original workbooks stay in the ignored `paper/cache/` directory.
