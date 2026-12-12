# Recorded calibration runs of the family-aware parametric bootstrap

Script: `analysis/bootstrap_calibration.py` (simulation only). Run on 2026-12-12 on the code of commit
6b95859 plus the round-9 changes of `analysis/qt45_error_models.py` (they do not touch
`parametric_delta_bic`). Nominal level 0.05, rejection means p_mc <= 0.05. Families: geometric size,
mean 5, G molecules; "noise = 0.2" means 20% of reads carry one extra single-triplet error.
After the runs the Wilson interval was clipped to [0, 1]; the runs printed `-0.000` for 0.000.

## Run 1: `python -m analysis.bootstrap_calibration --K 200 --B 199 --pair ind-clu` (G = 120, seed 11; 35 s)
| scenario | method | rejections | rate | 95% Wilson interval |
|---|---|---|---|---|
| null, exact copies | naive | 131/200 | 0.655 | 0.587 to 0.717 |
| null, exact copies | family-aware | 8/200 | 0.040 | 0.020 to 0.077 |
| null, copies with extra errors | naive | 97/200 | 0.485 | 0.417 to 0.554 |
| null, copies with extra errors | family-aware | 4/200 | 0.020 | 0.008 to 0.050 |
| power, clustered data (G = 300) | naive | 200/200 | 1.000 | 0.981 to 1.000 |
| power, clustered data (G = 300) | family-aware | 200/200 | 1.000 | 0.981 to 1.000 |

## Run 2: `python -m analysis.bootstrap_calibration --K 40 --B 99 --G 120 --pair het-cluhet --seed 11` (about 13 min)
| scenario | method | rejections | rate | 95% Wilson interval |
|---|---|---|---|---|
| null, exact copies | naive | 23/40 | 0.575 | 0.422 to 0.715 |
| null, exact copies | family-aware | 0/40 | 0.000 | 0.000 to 0.088 |
| null, copies with extra errors | naive | 9/40 | 0.225 | 0.123 to 0.375 |
| null, copies with extra errors | family-aware | 1/40 | 0.025 | 0.004 to 0.129 |
| power, clustered data (G = 300) | naive | 40/40 | 1.000 | 0.912 to 1.000 |
| power, clustered data (G = 300) | family-aware | 40/40 | 1.000 | 0.912 to 1.000 |

## Reading
The naive call rejects a true null in 22% to 66% of datasets at nominal 5%. The family-aware call is at or below nominal in all four null scenarios (the nominal 0.05 lies inside or above every interval), i.e. it is not anticonservative here, and it keeps full power on strongly clustered data. Run 2 has K = 40, so its intervals are wide and cannot tell nominal from conservative. The method is calibrated only for these simulated structures: exact or near-identical copies, two model pairs, one cluster strength. It has not been tested for other family-size distributions, for heterogeneous PCR error, or for weak clustering (power at small effect sizes is unknown).
