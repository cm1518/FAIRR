# Asymmetries Everywhere?

## Notes for the author

These notes are separate from the anonymous manuscript. The paper studies U.S. estimates of sign asymmetry and the conditions needed to interpret them. Its most important unresolved question is whether any of the estimated differences can be attributed to the sign of a structural shock after allowing for the timing and measurement of large innovations.

### 1. Audience and current contribution

The paper is an empirical macroeconomics paper with a measurement contribution. A general economics reader should care because a mean-zero policy mistake has an expected output cost when equally large mistakes in the two directions have different effects. A researcher studying another kind of shock can apply the same diagnostic before estimating the two effects.

The strongest evidence concerns **what generates the estimated differences**. The main limit on a general-interest claim about structural transmission is that neither the monetary readings nor the oil announcement surprises isolate the sign gap precisely. Low power, large contributions from a few dates and poor mixing of the joint sampler are additional constraints. A broader panel alone cannot resolve them.

### 2. Two claims worth retaining

* **Economic finding.** For four familiar U.S. shock measures, the estimated one-year GDP response to opposite shocks sums to −0.94 log points on average. The preceding year already shows −0.88. Holding the factor response space and dates fixed, adding lagged factors moves the estimate to −0.20. This is an empirical statement about the timing of the variation behind measured asymmetries.
* **Inference.** Unpredictable direction can coexist with predictable magnitude. That distinction matters twice. Large realizations can coincide with preexisting weakness, and measurement error can attenuate sensitivity to size much more than sensitivity to direction. A linear first stage alone cannot settle either issue.

### 3. Assessment of the argument

| Criterion | Assessment | Evidence and concrete repair |
|---|---|---|
| Economic object travels across questions | Strong | The equal-probability experiment works for a rate error or oil news. Keep the log-growth interpretation. For a welfare claim, specify preferences and equilibrium responses. |
| Estimand precedes estimator | Strong | Equation (1) defines the sum and negative-unit convention before any model. In each new application, report the two signed responses alongside the sum. |
| Information accounting | Mixed | One lagged factor vector, distinct release dates, instruments and survey medians have explicit roles. Obtain a real-time panel and reproduce factor extraction on each information set before claiming the state was observable to policymakers. |
| Evidence supports the strength of the claim | Mixed | The two-outcome paired test is more favorable than the 16-comparison adjustment. Keep both results and predefine one family for a new sample. |
| Independent implications and transportability | Mixed | The dated survey, held-out blocks and availability-matched simulations offer checks. The survey output result disappears from 1992 on. Test a fixed specification in an independently dated policy episode or second economy. |
| Consequence for a familiar economic benchmark | Mixed | A linear model puts the expected growth effect of the lottery at zero. Estimate a defensible structural policy gap before translating the estimates into a counterfactual cost of policy errors. |
| Evidence increases in difficulty | Strong | The draft moves from pre-shock outcomes to conditional common responses, instrument restrictions and tests with known truth. Retain the weak-instrument exercises and failed chains when shortening the paper. |
| Portable conclusion and next test | Strong | The diagnostic asks what predicts magnitude and how reliably the instrument measures it. Apply the same two checks with independently constructed readings and an untouched validation period. |

### 4. What supplies each result?

| Source or choice | What it supplies | What still needs justification |
|---|---|---|
| October 2026 FRED-QD and historical shock measures | Transformed common and raw outcomes, signs, timing and support | Revised series, policy information effects, fiscal anticipation, cyclical TFP measurement and selection into the balanced panel |
| Prior-quarter Philadelphia Fed survey and quarterly real-time vintages | An outlook recorded before the shock quarter and matched realizations | Survey timing before 1990, changing output concepts and historical shock estimates that can use later information |
| Normalization | Standard deviation per measure, recorded zeros, equal weights across measures, quarter of impact counted first | Equal standard deviations have different resource implications. A pooled gap depends on these weights. |
| Factor FAIR | Low-rank propagation, equal factor and shock counts, unrestricted impact and smooth positive lags | Orthogonality of the omitted terms to both signed parts, strength of the extraction panel, informative factor count and approximation error |
| Mixed impact determinants | Uniqueness of a shock vector conditional on coefficients, factors and initial histories | Economic label, factor orientation and initial conditions require their own restrictions. The result makes no claim about identifying more shocks than factors. |
| Repeated measurements | A product moment under independent errors, symmetry and a known third absolute moment | The two monetary readings may share information. The oil design requires exclusion for magnitude as well as direction. |
| Priors and support | An explicit joint likelihood benchmark, including restrictions on impacts and proxy reliability | Main projections use no posterior weights. A prior or orientation restriction can matter greatly in a weakly identified model. |
| Computation | Repeated-seed power, coverage, Geweke tests and chain comparisons | Only 77 of 192 simulated fits pass. The original U.S. likelihood runs pass none of eight primary checks. In the [follow-up comparison](us_mixing/README.md), both tempered samplers pass for monetary policy alone. Finite-chain summaries cannot establish exact posterior coverage. |

### 5. Claim ladder

**Established in the reported sample and designs.** Large shocks line up with preexisting weakness. The paired adjustment is economically large and concentrated in a few episodes. A simple stochastic-volatility model generates an apparent difference under symmetry. Power in the simulated panels can be low even under substantial asymmetry.

**Requires new evidence.** A causal claim for a particular policy shock needs better information about magnitude and a defensible exclusion restriction. A statement about the prevalence of asymmetry across countries, institutions or decades needs a genuinely independent test. Replacing the limited-information estimator with joint posterior results requires a demonstrated solution to mixing on those specific panels.

**Unsupported.** The results do not establish universal symmetry, a fraction of structurally asymmetric industries, an optimal level of policy volatility, or a reliable ordering among the four joint samplers. The eight GDP and unemployment contrasts and the 836 panel contrasts answer different questions.

### 6. Highest-return revision with the existing evidence

Keep the question mark. Lead with the signed policy experiment, then show that the economy is already weak before large shocks. Explain why an attractive, smooth impulse response can inherit the shape of an omitted shock. Give the conditional estimates and their uncertainty before describing computational details. If space is tight, move more implementation details to the appendix and preserve the power comparison and survey caveat in the main text.

### 7. Highest-return additional evidence

The most useful next study would measure **the same policy news twice using genuinely independent information**. Define a common target and time window before looking at outcomes. Audit the two construction methods for shared errors or news about future activity. Estimate the covariance of the readings and the product moment, report its weak-identification robust set and test signed and absolute pre-shock balance. Freeze the state controls and horizon in advance. If the covariance cannot support a bounded set even with these readings, the design is uninformative about the quantitative policy question. A narrower interval based on assuming independence without an institutional reason would add little.

### 8. Five-paragraph introduction plan

1. Open with a central bank making equally likely tightening and easing errors and the expected growth effect.
2. Report the unadjusted average and the preceding-year result that makes a causal reading difficult.
3. Define the two roles of factors and explain how unpredictable direction can coexist with predictable magnitude.
4. Give the paired changes, the two downturns, and the imperfect confirmation in dated forecasts.
5. State what a noisy instrument must measure, how much power the tests have and why a linear policy benchmark remains open to challenge. Then locate the differences from the closest papers.

### 9. What can be revised and what needs research?

Wording, ordering, units and the choice of which existing tables to move to an appendix can change without new estimates. New causal language, a monetary welfare calculation, real-time factor extraction, a claim about another country or a claim about a converged likelihood all require new research. The public results and rerun commands are in the [replication guide](README.md).

## Before circulation or submission

* Confirm authorship, affiliation, date, acknowledgments, support and the credit due for the original FAIRR software. The working title page and slides assume Christian Matthes as sole author. Treat the current draft and research judgments as material for independent author review.
* Check the [AER submission instructions](https://www.aeaweb.org/journals/aer/submissions) at the time of submission. The manuscript is anonymous and the author title page is separate. Prepare author-specific disclosure statements and determine any applicable institutional review requirements. No conflict, funding or review-status declaration has been made on the author's behalf.
* Confirm the data providers' terms and permanent replication access before submitting. A fresh checkout uses public downloads with checksums. Raw third-party workbooks are excluded from the repository. The repository, slides and these notes identify the author and should be handled separately from an anonymous manuscript.
* Proposed description of AI assistance for author review under the AER instructions follows.

> I used OpenAI's ChatGPT and Codex to help develop and draft the manuscript, derive and check model implications, locate and summarize related research, prepare data and code, run simulations and empirical estimations, analyze the results, and prepare the figures, tables, replication materials and slides.

The author should revise the disclosure to reflect the final workflow and verify all derivations, references, computations and interpretations independently. No journal submission has been made.
