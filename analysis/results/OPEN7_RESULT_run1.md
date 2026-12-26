# OPEN-7: compensating deletions and insertions against the read rules (run 1)

Synthetic reads only. Nothing here is about real QT45 reads, and no label or threshold is built on it.

| item | value |
|---|---|
| design | `SCENARIOS_OPEN7.md`, committed before the run (`0da4663396146ed4094908e58d60d1e799636ab2`) |
| code | the same commit, clean checkout (`open7_run1/run_report_1.json`) |
| command | `python3 -I analysis/open7_scenarios.py run --out analysis/results/open7_run1 --jobs 2` |
| run by | Claude, 2026-12-26 |
| data | GPT's generators (arms H, L3, M: 12 arms); 2 strands; 10 repetitions; 50,000 reads each; 240 data sets, none failed |
| tables | `python3 -I analysis/open7_scenarios.py summary analysis/results/open7_run1` (below, unchanged) |

## What the tables show

The reading is Claude's; the second analyst has not seen it. Ranges are over all data sets of a family, not medians.

1. **"saving 0" admits reads with a compensating pair far more often than the registered rule.** Short slippage (H):
   8.5 to 11.2 % of the reads that carry a pair enter, against 0 to 0.8 % under `registered`. Three-base pairs (L3):
   12.5 to 16.2 % against 1.7 to 3.5 %. Under "saving <= 1": 14 to 18 % and 22 to 26 %.
2. **The admitted pairs raise R0 far above 1.** M arms with rate 0.005 and pairs in 20 % of reads: median R0 5.1 to
   6.2 under "saving 0" where the reads without a pair give about 1.0. With rate 0.02: 1.9 to 2.7. With no true error
   at all (H): 6.5 to 7.5. The admitted reads are the ones whose two indels lie close together, so their mismatches
   are clustered.
3. **The registered rule is not clean either.** It is near or below 1 in the H mixtures (0.71 to 0.88, the selection
   of [OPEN-7] included), but three-base pairs at a low error rate give 1.8 to 3.7 where the truth is 1.0.
4. **The frame contrast did not move.** R1 and R2 rise with R0, and E under "saving 0" lies between 0.69 and 1.15 in
   all 240 data sets, far below what a triplet event gives (next sentences). E under `registered` is NOT
   ESTIMABLE in 110 of 240 data sets and ranges from -7.8 to 1.6 in the others. For comparison, a whole triplet
   planted in 2 % of reads gives E of about 3.3 to 3.5 under "saving 0" (computed from the R0, R1, R2 of section 3 of
   `SELECTION_BIAS_round30.txt`, another simulator).
5. **Consequence.** No unit-cost rule is free of both faults: two substitutions and one deletion plus one insertion
   can cost the same, and then the read cannot say which happened. The strict rule loses close true errors; "saving 0"
   admits some compensating indels. **R0 alone can therefore not be read as co-occurrence of substitutions under
   either rule.** OPEN-7 stays open; the pipeline now computes both sets side by side.

## Not tested

- Pairs placed **on** triplet boundaries (one whole triplet lost and another gained). GPT's generators put the places
  independently of the boundaries. Such a pair could give a frame contrast, and it would be a triplet-level event of
  another kind. An arm for it has to be registered before it is run; none was added after seeing these results.
- The indel rate of the real reads, which this pipeline has not measured. The rates 0.05 and 0.20 of pairs per read
  are stress values, not estimates.

## Tables

data sets: 240, failed: 0

### Share of the reads that carry a pair and enter the matrix

| arm | strand | registered | saving 0 | saving <= 1 | all | runs with a value |
|---|---|---:|---:|---:|---:|---:|
| H-p05 | minus | 0.002 | 0.097 | 0.158 | 1.000 | 10/10/10/10 |
| H-p05 | plus | 0.001 | 0.095 | 0.154 | 1.000 | 10/10/10/10 |
| H-p20 | minus | 0.002 | 0.102 | 0.161 | 1.000 | 10/10/10/10 |
| H-p20 | plus | 0.001 | 0.097 | 0.157 | 1.000 | 10/10/10/10 |
| L3-p05 | minus | 0.026 | 0.139 | 0.247 | 1.000 | 10/10/10/10 |
| L3-p05 | plus | 0.025 | 0.140 | 0.246 | 1.000 | 10/10/10/10 |
| L3-p20 | minus | 0.027 | 0.140 | 0.242 | 1.000 | 10/10/10/10 |
| L3-p20 | plus | 0.027 | 0.139 | 0.241 | 1.000 | 10/10/10/10 |
| M-s005-H-p05 | minus | 0.002 | 0.099 | 0.158 | 1.000 | 10/10/10/10 |
| M-s005-H-p05 | plus | 0.002 | 0.103 | 0.162 | 1.000 | 10/10/10/10 |
| M-s005-H-p20 | minus | 0.003 | 0.103 | 0.163 | 1.000 | 10/10/10/10 |
| M-s005-H-p20 | plus | 0.002 | 0.099 | 0.158 | 1.000 | 10/10/10/10 |
| M-s005-L3-p05 | minus | 0.026 | 0.142 | 0.243 | 1.000 | 10/10/10/10 |
| M-s005-L3-p05 | plus | 0.027 | 0.137 | 0.240 | 1.000 | 10/10/10/10 |
| M-s005-L3-p20 | minus | 0.026 | 0.139 | 0.241 | 1.000 | 10/10/10/10 |
| M-s005-L3-p20 | plus | 0.027 | 0.139 | 0.241 | 1.000 | 10/10/10/10 |
| M-s020-H-p05 | minus | 0.004 | 0.101 | 0.161 | 1.000 | 10/10/10/10 |
| M-s020-H-p05 | plus | 0.003 | 0.101 | 0.161 | 1.000 | 10/10/10/10 |
| M-s020-H-p20 | minus | 0.004 | 0.104 | 0.166 | 1.000 | 10/10/10/10 |
| M-s020-H-p20 | plus | 0.003 | 0.100 | 0.159 | 1.000 | 10/10/10/10 |
| M-s020-L3-p05 | minus | 0.029 | 0.142 | 0.244 | 1.000 | 10/10/10/10 |
| M-s020-L3-p05 | plus | 0.027 | 0.139 | 0.237 | 1.000 | 10/10/10/10 |
| M-s020-L3-p20 | minus | 0.028 | 0.139 | 0.243 | 1.000 | 10/10/10/10 |
| M-s020-L3-p20 | plus | 0.027 | 0.142 | 0.245 | 1.000 | 10/10/10/10 |

### R0

| arm | strand | registered | saving 0 | saving <= 1 | all | truth | runs with a value |
|---|---|---:|---:|---:|---:|---:|---:|
| H-p05 | minus | 0.000 | 6.509 | 5.451 | 1.655 | n/e | 9/10/10/10 |
| H-p05 | plus | n/e | 7.463 | 6.521 | 1.739 | n/e | 0/10/10/10 |
| H-p20 | minus | 0.000 | 6.584 | 5.756 | 1.646 | n/e | 10/10/10/10 |
| H-p20 | plus | n/e | 7.409 | 6.392 | 1.728 | n/e | 0/10/10/10 |
| L3-p05 | minus | 5.449 | 5.682 | 5.299 | 1.619 | n/e | 10/10/10/10 |
| L3-p05 | plus | 5.225 | 5.794 | 5.159 | 1.768 | n/e | 10/10/10/10 |
| L3-p20 | minus | 5.837 | 5.766 | 5.297 | 1.616 | n/e | 10/10/10/10 |
| L3-p20 | plus | 5.522 | 5.850 | 5.189 | 1.763 | n/e | 10/10/10/10 |
| M-s005-H-p05 | minus | 0.884 | 3.577 | 4.500 | 1.739 | 1.114 | 10/10/10/10 |
| M-s005-H-p05 | plus | 0.780 | 4.053 | 4.919 | 1.766 | 0.995 | 10/10/10/10 |
| M-s005-H-p20 | minus | 0.825 | 5.671 | 5.818 | 1.661 | 0.989 | 10/10/10/10 |
| M-s005-H-p20 | plus | 0.827 | 6.167 | 6.249 | 1.728 | 1.064 | 10/10/10/10 |
| M-s005-L3-p05 | minus | 1.845 | 4.331 | 4.609 | 1.687 | 1.016 | 10/10/10/10 |
| M-s005-L3-p05 | plus | 1.801 | 4.465 | 4.603 | 1.842 | 1.053 | 10/10/10/10 |
| M-s005-L3-p20 | minus | 3.537 | 5.129 | 4.972 | 1.632 | 1.010 | 10/10/10/10 |
| M-s005-L3-p20 | plus | 3.683 | 5.398 | 4.941 | 1.777 | 1.070 | 10/10/10/10 |
| M-s020-H-p05 | minus | 0.808 | 1.246 | 1.474 | 1.687 | 1.015 | 10/10/10/10 |
| M-s020-H-p05 | plus | 0.709 | 1.254 | 1.520 | 1.690 | 0.979 | 10/10/10/10 |
| M-s020-H-p20 | minus | 0.813 | 1.926 | 2.541 | 1.660 | 1.011 | 10/10/10/10 |
| M-s020-H-p20 | plus | 0.720 | 2.053 | 2.709 | 1.696 | 0.988 | 10/10/10/10 |
| M-s020-L3-p05 | minus | 0.889 | 1.608 | 2.042 | 1.653 | 1.020 | 10/10/10/10 |
| M-s020-L3-p05 | plus | 0.776 | 1.576 | 2.026 | 1.781 | 0.983 | 10/10/10/10 |
| M-s020-L3-p20 | minus | 1.138 | 2.620 | 3.179 | 1.619 | 0.988 | 10/10/10/10 |
| M-s020-L3-p20 | plus | 1.072 | 2.734 | 3.222 | 1.757 | 1.008 | 10/10/10/10 |

### E

| arm | strand | registered | saving 0 | saving <= 1 | all | truth | runs with a value |
|---|---|---:|---:|---:|---:|---:|---:|
| H-p05 | minus | -1.31 | 0.84 | 0.83 | 1.00 | n/e | 9/10/10/10 |
| H-p05 | plus | n/e | 1.05 | 1.03 | 0.96 | n/e | 0/10/10/10 |
| H-p20 | minus | -5.52 | 0.82 | 0.82 | 0.99 | n/e | 10/10/10/10 |
| H-p20 | plus | n/e | 1.03 | 1.01 | 0.96 | n/e | 0/10/10/10 |
| L3-p05 | minus | 1.01 | 0.96 | 0.94 | 0.86 | n/e | 10/10/10/10 |
| L3-p05 | plus | 0.88 | 0.99 | 0.98 | 0.98 | n/e | 10/10/10/10 |
| L3-p20 | minus | 1.01 | 0.95 | 0.93 | 0.86 | n/e | 10/10/10/10 |
| L3-p20 | plus | 0.87 | 0.99 | 0.97 | 0.98 | n/e | 10/10/10/10 |
| M-s005-H-p05 | minus | n/e | 0.88 | 0.80 | 0.96 | 0.66 | 0/10/10/10 |
| M-s005-H-p05 | plus | 0.16 | 1.00 | 0.94 | 0.94 | 0.08 | 1/10/10/10 |
| M-s005-H-p20 | minus | -0.98 | 0.86 | 0.82 | 0.99 | 0.42 | 10/10/10/10 |
| M-s005-H-p20 | plus | n/e | 1.04 | 0.97 | 0.96 | 1.20 | 0/10/10/10 |
| M-s005-L3-p05 | minus | 0.99 | 0.89 | 0.88 | 0.84 | 0.51 | 10/10/10/10 |
| M-s005-L3-p05 | plus | 0.96 | 0.98 | 0.92 | 0.97 | 1.06 | 10/10/10/10 |
| M-s005-L3-p20 | minus | 0.88 | 0.90 | 0.91 | 0.86 | 0.37 | 10/10/10/10 |
| M-s005-L3-p20 | plus | 0.99 | 1.01 | 0.96 | 0.97 | 0.33 | 10/10/10/10 |
| M-s020-H-p05 | minus | n/e | 0.80 | 0.79 | 0.92 | 0.40 | 0/10/10/10 |
| M-s020-H-p05 | plus | n/e | 0.94 | 0.90 | 0.92 | -0.10 | 0/10/10/10 |
| M-s020-H-p20 | minus | n/e | 0.83 | 0.80 | 0.96 | 0.42 | 0/10/10/10 |
| M-s020-H-p20 | plus | n/e | 1.01 | 0.96 | 0.94 | 0.22 | 0/10/10/10 |
| M-s020-L3-p05 | minus | n/e | 0.88 | 0.86 | 0.81 | 0.57 | 0/10/10/10 |
| M-s020-L3-p05 | plus | n/e | 0.99 | 0.92 | 0.95 | 0.57 | 0/10/10/10 |
| M-s020-L3-p20 | minus | 0.89 | 0.87 | 0.88 | 0.84 | -0.27 | 10/10/10/10 |
| M-s020-L3-p20 | plus | 0.60 | 0.98 | 0.93 | 0.96 | 0.37 | 10/10/10/10 |

### Reads and ties (medians)

| arm | strand | reads with a pair | gap_tied | of them with a pair | N registered | N saving 0 | N saving <= 1 |
|---|---|---:|---:|---:|---:|---:|---:|
| H-p05 | minus | 2501 | 242 | 242 | 47502 | 47750 | 47906 |
| H-p05 | plus | 2520 | 236 | 236 | 47483 | 47724 | 47870 |
| H-p20 | minus | 10033 | 1004 | 1004 | 39982 | 41000 | 41558 |
| H-p20 | plus | 9950 | 964 | 964 | 40066 | 41027 | 41600 |
| L3-p05 | minus | 2516 | 282 | 282 | 47550 | 47841 | 48104 |
| L3-p05 | plus | 2506 | 286 | 286 | 47564 | 47850 | 48110 |
| L3-p20 | minus | 10000 | 1134 | 1134 | 40276 | 41404 | 42434 |
| L3-p20 | plus | 9953 | 1119 | 1119 | 40305 | 41414 | 42444 |
| M-s005-H-p05 | minus | 2498 | 262 | 243 | 47488 | 47751 | 47904 |
| M-s005-H-p05 | plus | 2525 | 283 | 258 | 47458 | 47727 | 47874 |
| M-s005-H-p20 | minus | 9976 | 1037 | 1018 | 40030 | 41031 | 41616 |
| M-s005-H-p20 | plus | 9998 | 992 | 976 | 40003 | 40990 | 41580 |
| M-s005-L3-p05 | minus | 2514 | 314 | 291 | 47524 | 47842 | 48098 |
| M-s005-L3-p05 | plus | 2507 | 300 | 276 | 47554 | 47841 | 48097 |
| M-s005-L3-p20 | minus | 9984 | 1139 | 1118 | 40256 | 41414 | 42446 |
| M-s005-L3-p20 | plus | 10007 | 1136 | 1112 | 40236 | 41378 | 42404 |
| M-s020-H-p05 | minus | 2504 | 628 | 244 | 47119 | 47744 | 47898 |
| M-s020-H-p05 | plus | 2502 | 638 | 237 | 47108 | 47756 | 47900 |
| M-s020-H-p20 | minus | 10016 | 1344 | 1002 | 39670 | 41024 | 41640 |
| M-s020-H-p20 | plus | 10046 | 1311 | 976 | 39644 | 40958 | 41560 |
| M-s020-L3-p05 | minus | 2526 | 668 | 288 | 47139 | 47828 | 48078 |
| M-s020-L3-p05 | plus | 2530 | 675 | 284 | 47146 | 47825 | 48070 |
| M-s020-L3-p20 | minus | 9950 | 1446 | 1112 | 39958 | 41413 | 42445 |
| M-s020-L3-p20 | plus | 9942 | 1452 | 1139 | 39994 | 41456 | 42490 |
