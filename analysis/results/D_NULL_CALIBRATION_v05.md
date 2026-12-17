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
