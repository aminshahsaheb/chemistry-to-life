# D against its own null: pilot calibration on synthetic data (PREREG v0.5, ledger C-107 to C-110)

Synthetic data written by Claude, plus the two hidden-class specifications GPT gave in round 19. Nothing here touches
real reads. These are PILOT numbers (few data sets per row, B of 60 to 150); they are not used to set a threshold and
every row needs more data sets and B >= 1000 before it could be cited as a calibration (OPEN-1, OPEN-4).

Reproduce: `python3 -m analysis.d_null_calibration --K 4 --B 150 --Bref 60 --only <names>` (seed 2026, N = 50,000 reads,
minus geometry unless the name starts with "(+)"; the (+) rows use the 39 triplet columns, hexamer removed first).
"fixed rates": the null draws keep the fitted pooled rates and the E of the data. "refit": every draw refits the
pooled rates and recomputes E from them (as the observed D was computed). "above 97.5th": share of data sets whose D is
above the 97.5th percentile of that null.

| scenario | R0 / R1 / R2 (median) | E (median) | D (median) | D / null, fixed rates | above 97.5th | D / null, refit | above 97.5th |
|---|---|---|---|---|---|---|---|
| ind0.005 | 1.09 / 1.03 / 1.03 | 0.39 | 0.278 | 0.92 | 0.00 | 0.93 | 0.00 |
| ind0.01 | 1.01 / 0.97 / 1.01 | n/e | 0.148 | 0.97 | 0.00 | 0.99 | 0.00 |
| ind0.02 | 0.99 / 0.99 / 0.97 | 0.33 | 0.073 | 0.99 | 0.25 | 1.03 | 0.25 |
| ind0.05 | 1.00 / 1.01 / 1.00 | n/e | 0.030 | 0.90 | 0.00 | 1.02 | 0.00 |
| parity | 1.81 / 1.24 / 1.24 | 3.33 | 0.019 | 0.93 | 0.00 | 1.12 | 0.50 |
| hidden-alt-50/50 | 1.85 / 0.77 / 0.74 | n/e | 1.295 | 60.74 | 1.00 | 73.07 | 1.00 |
| hidden-90/10 (GPT A) | 1.05 / 0.99 / 0.99 | n/e | 0.063 | 1.99 | 1.00 | 2.26 | 1.00 |
| hidden-70/20/10 (GPT B) | 1.01 / 1.00 / 0.99 | n/e | 0.028 | 0.90 | 0.00 | 1.02 | 0.00 |
| triplet clustering | 3.05 / 1.95 / 1.35 | 2.13 | 0.034 | 1.20 | 1.00 | 1.37 | 1.00 |
| proximity | 3.78 / 3.73 / 3.76 | 1.01 | 0.223 | 7.57 | 1.00 | 8.77 | 1.00 |
| whole triplet 5% | 3.42 / 1.74 / 1.74 | 3.23 | 0.049 | 1.11 | 0.50 | 1.21 | 0.75 |
| (+) hexamer independent | 1.04 / 0.99 / 1.00 | n/e | 0.069 | 0.91 | 0.00 | 0.95 | 0.00 |
| (+) hexamer burst | 1.01 / 0.97 / 1.00 | 0.28 | 0.072 | 0.95 | 0.00 | 0.99 | 0.00 |
| (+) triplet clustering + hexamer burst | 3.00 / 1.94 / 1.33 | 2.12 | 0.037 | 1.27 | 1.00 | 1.45 | 1.00 |

K = 4 data sets per row, B = 150 fixed-rate draws and 60 refit draws, except two larger repeats (K = 20, B = 100 fixed and
100 refit draws, seed 31): ind0.02 gave 0.97 / 0.00 (fixed) and 1.02 / 0.00 (refit); parity gave 0.97 / 0.00 (fixed) and
1.16 / 0.50 (refit). n/e = not estimable (both control frames within 0.05 of 1 or below).

Outer-replicate runs for independent errors with the fixed-rate null (K = 60, B = 300, N = 50,000, seeds 20261217 and
20261218, minus geometry), mean ratio (min to max), share of ratios above 1, share of data sets with D above the null
97.5th percentile: rate 0.005: 0.993 (0.86 to 1.34), 0.43, 0.017; rate 0.01: 0.973 (0.83 to 1.12), 0.32, 0.000; rate 0.02:
0.935 (0.79 to 1.09), 0.10, 0.000. (Rate 0.05 did not finish in the time allowed.)

Refit test (N = 20,000, K = 12 data sets per rate, B = 50 draws per null, independent errors): fixed-rate null ratio
0.941 (0.83 to 1.01) at rate 0.02 and 0.881 (0.81 to 1.01) at 0.05; refit null 0.991 (0.88 to 1.07) and 0.996 (0.90 to 1.15).

What the table says, and does not say: independent errors give a ratio near 1 with the refit null (0.93 to 1.03 here),
about 0.88 to 0.97 with fixed rates. Hidden classes (alternating 50/50, GPT A 90/10) and proximity dependence are far above
the null. GPT B (70/20/10, weak differences) and the pairwise-balanced parity profiles are at or near 1 with the fixed-rate
null; with the refit null parity gives a small excess (1.12 to 1.16, half of the data sets above the 97.5th percentile in
this pilot), so "invisible" holds for the fixed-rate null only. Triplet-aligned dependence gives 1.2 to 1.5, which is
inside the range that parity (1.16) and weak hidden classes could also produce at other settings: D against its null does
not separate triplet-aligned dependence from hidden classes, and no margin on the ratio is proposed (GPT round 19 agrees).

## Round 21: independent confirmation (ledger C-114 to C-117)

GPT's own implementation of the refit null (numpy and C++, `rounds/raw/round20_gpt_refit_run/`, written without importing
this repository) was run on 40 independent-error data sets: N = 20,000 reads, B = 1000 draws, 10 data sets per rate.
Recomputed here from his row file (`tests/test_numbers.py::test_gpt_refit_rows_reproduce_his_summary_table`):

| per-position error rate | mean D / null mean | range of the 10 ratios | ratios above 1 | D above own 97.5th percentile | mean fraction of draws at or above D |
|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.998 | 0.746 to 1.209 | 6 of 10 | 0 of 10 | 0.483 |
| 0.010 | 1.010 | 0.837 to 1.200 | 6 of 10 | 1 of 10 | 0.456 |
| 0.020 | 1.011 | 0.903 to 1.103 | 5 of 10 | 0 of 10 | 0.452 |
| 0.050 | 1.038 | 0.877 to 1.138 | 8 of 10 | 1 of 10 | 0.332 |

2 of 40 data sets lie above their own 97.5th percentile; under a true 2.5 percent rate 2 or more of 40 occur with
probability 0.264. These means agree with the refit means of the pilot above (0.991 and 0.996 at rates 0.02 and 0.05).

Agreement of the implementations (C-115): the same matrices through his numpy script and `cross_structure(refit=True)`
give D equal to 1e-16 (four matrices) and null means that differ by 0.11 percent (N 20,000, rate 0.005, B 2400) and
0.08 percent (N 20,000, rate 0.05, B 2400); both are 0.4 standard errors. Differences of 1 to 2 percent at B 60 to 400
were Monte Carlo noise. His C++ program reproduces its own stored rows exactly (two rows rerun). One bookkeeping error
in his rows (null_seed of row 33, X-48) does not change a number.

Parity profile, 8 matrices (`python3 -m analysis.parity_replicates --N 50000 --K 8 --B 250 --seed 31000`, my code):
D / null mean 1.220, 1.118, 1.116, 1.273, 1.154, 1.128, 1.188, 1.050 (mean 1.156); 4 of 8 above their own 97.5th
percentile (percentile from 250 draws, rough). His single matrix (1.133, 34 of 1000 draws at or above D) is inside this
range.

Reading: the ratio of one independent-error data set scatters by about 0.2 at rate 0.005, parity gives 1.05 to 1.27 and
weak triplet-aligned dependence 1.2 to 1.5. The ranges overlap, so there is still no margin (C-117) and the outputs stay
numbers. Limits: synthetic data from generators written by Claude and GPT, K = 8 for parity, B = 250 there, N 20,000 to
50,000 (not 500,000), and the explanation of why the fixed-rate null is biased low (C-107) is supported only by the
contrast of the two nulls.

## Round 22: 500,000 reads (ledger C-118 to C-121)

GPT's stand-alone C++ program (`rounds/raw/round21_gpt_scale_run/round21_scale_refit.cpp`, sha256 65d649951377eba262df1d2a7603143ecadd91a13b08712b6d398aebc6fa4075; the repository is not imported) was run at N 500,000 and B 1000 with ten data sets per rate. Claude recomputed every number below from his stored rows and stored null draws (`tests/test_numbers.py`) and recompiled the program in an isolated directory; the stored first row reproduces exactly.

| Rate | N | B | Data sets | Mean D / null mean | Range | Above own 97.5th percentile | Mean fraction of draws at or above D |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 500,000 | 1000 | 10 | 0.981 | 0.918 to 1.080 | 0 of 10 | 0.596 |
| 0.02 | 500,000 | 1000 | 10 | 1.002 | 0.907 to 1.090 | 0 of 10 | 0.489 |
| 0.05 | 500,000 | 1000 | 10 | 1.020 | 0.877 to 1.134 | 0 of 10 | 0.418 |

Thirty data sets, none above their own 97.5th percentile; under a true 2.5 percent rate zero of 30 occurs with probability 0.47, so this neither supports nor contradicts the nominal level.

Parity profile at N 500,000, one matrix (data seed 20265217): D 0.00652486745, null mean 0.005467035, null SD 0.000387565, null 97.5th percentile 0.006225129, ratio 1.193, 1 of 1000 null draws at or above D. The ten null batches (100 draws each) regenerate the same matrix; they are not ten parity data sets. One batch that GPT excluded (null seed 21366217) is not supplied (C-121).

Sampler cross-check (C-120): the same 50,000-read parity matrix (data seed 314159, dumped by GPT's program; D 0.01874172997 in both) through his block sampler (B 10,000: null mean 0.017298, SD 0.001206, 97.5th percentile 0.019678) and the exact sampler of this repository (B 8,200: 0.017292, 0.001227, 0.019688). Differences: mean 0.03 percent, SD 1.7 percent, percentile 0.05 percent. Reproduce with `python3 -m analysis.null_sampler_crosscheck`.

Reading: at 500,000 reads the ratio for independent errors stays centred near 1 with a spread of about 0.1 (maximum 1.134 over 30 data sets) and the single parity matrix gives 1.19, above all of them and with D above the 97.5th percentile of its null. At 20,000 to 50,000 reads the two ranges overlapped (0.75 to 1.21 against 1.05 to 1.27). This points to a possible separation at large N, but it is one parity matrix with generator rates that were not matched to the independent-error rates, so no margin is set and D stays a number, not a test until more parity matrices at this N exist. Limits: synthetic data from generators written by Claude and GPT; one parity matrix; the sampler cross-check covers one matrix; the reason the fixed-rate null is low (C-107) is supported only by the contrast of the two nulls; no real reads.
