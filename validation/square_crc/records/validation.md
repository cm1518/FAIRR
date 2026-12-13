# Validation before production

The local macOS build used R 4.5.1, Apple clang 21 and the full package including the scalar Stan estimators. All 13 R test scripts passed, both standalone and in `R CMD check --no-manual --no-build-vignettes`. The check reported one installation warning. The R header `R_ext/Boolean.h` refers to a warning group (`-Wfixed-enum-extension`) that this compiler does not recognize.

I compared draws from the previous factor-only build and the new build with both additional switches off. All 24 seeded cases gave identical retained draws. The cases crossed recursive, dense and legacy impacts, symmetry and asymmetry, observed and instrumented targets, and either both original joint switches on or both off.

The [numerical checks](../../../tests/factor-blocks.R) exercise proposed slopes, forward and reverse Metropolis ratios, support rejection, the transport Jacobian, and adaptation. The [square system checks](../../../tests/factor-square.R) cover one to three factors and full shock reconstruction. The [Geweke and independent posterior checks](../../factor_fair/square/README.md) cover all four samplers.

CRC build 1943224 installed the same factor code in an isolated R 4.5.2 library, executed the five staged test scripts, and completed 32 short four-chain fits with interim and final report reconstruction. For the full-size simulated design, independent inversion recovered the two innovations to within $2\times 10^{-15}$ on the CRC host. The short fit acceptance check verifies the implementation and data flow. Its 80 sweeps do not establish convergence.

[Scientific source checksums](campaign.sha256) · [CRC environment](environment.txt) · [Native library checksum](native.sha256) · [Launch receipt](launch.tsv)
