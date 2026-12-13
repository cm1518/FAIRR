# Two factors and two structural shocks

The campaign returned **192 of 192** four-chain fits. 0 failed and 0 had no published checkpoint at collection.

A fit passes when every free impact contrast and both lag-three target contrasts have R-hat below 1.01 and bulk and tail ESS of at least 400. The denominator includes every scheduled fit. The recursive estimator fixes the activity response to shock 2 at zero. Under dense truth this restriction is false.

| Truth | Fit | Input | Sampler | Returned | Passed / planned | Median fit seconds |
|---|---|---|---|---:|---:|---:|
| recursive | recursive | observed | baseline | 6 | 3 / 6 | 1275.0 |
| recursive | recursive | observed | both | 6 | 3 / 6 | 1404.2 |
| recursive | recursive | observed | column | 6 | 3 / 6 | 1291.2 |
| recursive | recursive | observed | transport | 6 | 3 / 6 | 1348.7 |
| recursive | dense | observed | baseline | 6 | 2 / 6 | 1257.6 |
| recursive | dense | observed | both | 6 | 2 / 6 | 1447.8 |
| recursive | dense | observed | column | 6 | 2 / 6 | 1414.8 |
| recursive | dense | observed | transport | 6 | 2 / 6 | 1442.6 |
| recursive | recursive | two_weak | baseline | 6 | 1 / 6 | 3354.6 |
| recursive | recursive | two_weak | both | 6 | 0 / 6 | 3812.1 |
| recursive | recursive | two_weak | column | 6 | 0 / 6 | 2567.0 |
| recursive | recursive | two_weak | transport | 6 | 1 / 6 | 3693.4 |
| recursive | dense | two_weak | baseline | 6 | 3 / 6 | 2431.1 |
| recursive | dense | two_weak | both | 6 | 2 / 6 | 2993.9 |
| recursive | dense | two_weak | column | 6 | 3 / 6 | 2651.3 |
| recursive | dense | two_weak | transport | 6 | 2 / 6 | 2864.4 |
| dense | recursive | observed | baseline | 6 | 3 / 6 | 1228.3 |
| dense | recursive | observed | both | 6 | 3 / 6 | 1356.3 |
| dense | recursive | observed | column | 6 | 3 / 6 | 1273.5 |
| dense | recursive | observed | transport | 6 | 3 / 6 | 1354.8 |
| dense | dense | observed | baseline | 6 | 4 / 6 | 1366.5 |
| dense | dense | observed | both | 6 | 5 / 6 | 1478.0 |
| dense | dense | observed | column | 6 | 5 / 6 | 1302.3 |
| dense | dense | observed | transport | 6 | 5 / 6 | 1367.6 |
| dense | recursive | two_weak | baseline | 6 | 1 / 6 | 1465.5 |
| dense | recursive | two_weak | both | 6 | 1 / 6 | 1718.2 |
| dense | recursive | two_weak | column | 6 | 1 / 6 | 1523.2 |
| dense | recursive | two_weak | transport | 6 | 1 / 6 | 2297.1 |
| dense | dense | two_weak | baseline | 6 | 3 / 6 | 2494.3 |
| dense | dense | two_weak | both | 6 | 2 / 6 | 2959.7 |
| dense | dense | two_weak | column | 6 | 3 / 6 | 2738.6 |
| dense | dense | two_weak | transport | 6 | 2 / 6 | 2828.2 |

## Activity response to shock 2 on impact

The true asymmetry is 0.16 under dense truth and zero under recursive truth. Changes use matched four-way returns. Geometric mean throughput ratios use only quartets in which all four samplers passed for this contrast. Values above one favor the new sampler. The interaction is the combined effect beyond the separate changes on the additive or log scale.

| Truth | Input | Change | Quartets | Pass rate change | Qualified | Bulk ESS/s ratio | Tail ESS/s ratio |
|---|---|---|---:|---:|---:|---:|---:|
| recursive | observed | column | 6 | 0.000 | 3 | 0.985 | 0.856 |
| recursive | observed | transport | 6 | 0.000 | 3 | 0.615 | 0.613 |
| recursive | observed | both | 6 | 0.000 | 3 | 0.949 | 0.908 |
| recursive | observed | interaction | 6 | 0.000 | 3 | 1.567 | 1.731 |
| recursive | two_weak | column | 6 | 0.000 | 4 | 0.845 | 0.768 |
| recursive | two_weak | transport | 6 | 0.000 | 4 | 0.847 | 0.837 |
| recursive | two_weak | both | 6 | 0.000 | 4 | 0.786 | 0.805 |
| recursive | two_weak | interaction | 6 | 0.000 | 4 | 1.097 | 1.251 |
| dense | observed | column | 6 | 0.000 | 5 | 1.270 | 1.301 |
| dense | observed | transport | 6 | 0.000 | 5 | 1.107 | 1.094 |
| dense | observed | both | 6 | 0.000 | 5 | 1.067 | 1.061 |
| dense | observed | interaction | 6 | 0.000 | 5 | 0.759 | 0.745 |
| dense | two_weak | column | 6 | 0.000 | 2 | 1.223 | 1.163 |
| dense | two_weak | transport | 6 | -0.167 | 2 | 1.254 | 1.141 |
| dense | two_weak | both | 6 | -0.167 | 2 | 0.841 | 0.775 |
| dense | two_weak | interaction | 6 | 0.000 | 2 | 0.549 | 0.584 |

See [all paired comparisons](paired.csv), [response recovery](recovery.csv), [path recovery](paths.csv), [panel responses](panel.csv) and [proposal acceptance](acceptance.csv).
[Instrument reliability estimates](reliability.csv) use a true reliability of 0.25 for each reading.
