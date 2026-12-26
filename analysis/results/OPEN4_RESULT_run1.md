# OPEN-4: first run of the three independent generators (run 1)

Synthetic reads only. Nothing here is about real QT45 reads, and no label or threshold is built on it.

| item | value |
|---|---|
| code | commit `b061dd42534eb416644c7f189fbeb14fa48a809b`, clean checkout (`open4_run1/run_report_1.json`) |
| command | `python3 -I analysis/open4_scenarios.py run --out analysis/results/open4_run1 --jobs 2` |
| run by | Claude, 2026-12-26 |
| data | generators A, B, C of `SCENARIOS_OPEN4.md`; 2 strands; 10 repetitions; 50,000 reads each; 60 data sets, none failed |
| draws | null of D 1,000 (refit and fixed), recurrence null 10,000 |
| tables | `python3 -I analysis/open4_scenarios.py summary analysis/results/open4_run1` (below, unchanged) |

## What the tables show

The reading is Claude's; the second analyst has not seen it.

1. **The registered rule gives R0 below 1 for independent errors** (A: 0.80 and 0.73; B: 0.78 and 0.72, medians) while
   "saving 0" gives 0.98 to 1.06. The generators are GPT's, so the selection found in `SELECTION_BIAS_round30.txt`
   ([OPEN-7]) also appears in scenarios that Claude did not write.
2. **S0-direct ("all") is moved by very few reads.** In A it differs from "saving 0" by a median of 2 reads in 50,000,
   and its median R0 is 1.160 against 1.025 (-) and 1.155 against 1.058 (+). In repetitions 1 to 5 every such read had
   two indels, an insertion and a deletion that cancel.
3. **Local damage that ignores the frame (C)** gives a high R0 (medians 4.6 to 6.1) with R1 and R2 almost as high: E is
   about 1 (0.90 to 1.10 by rule and strand), so the frame controls do not read it as a triplet pattern. D is above the
   97.5th percentile of its refit null in 6 to 10 of 10 runs: neighbouring places on two sides of a triplet boundary.
4. **The recurrence ratio of section 6 is unstable when almost nothing recurs** (A and C): the null mean is near zero,
   so the ratio is 0 in most runs and reaches several hundred in others. The observed count and the percentiles carry
   the information there, not the ratio.
5. With 50,000 reads and independent errors the run-to-run range of R0 is wide at rate 0.005 (A under saving 0: 0.91 to
   1.22 on (-), 0.67 to 1.22 on (+)). A single file with R0 of 1.2 at this error rate is within what independent errors
   give here.

## Tables

data sets: 60, failed: 0

Median over the repetitions (minimum to maximum). The rules are those of analysis/selection_bias.py; `registered` is S0-model and `all` is S0-direct.

### Within-triplet statistic (section 5)

| generator | strand | rule | runs | N | reads with 2+ errors | R0 | R1 | R2 | D / refit null | runs with D above the null's 97.5th percentile |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | minus | registered | 10 | 49494 (49445 to 49527) | 1030 (990 to 1108) | 0.796 (0.701 to 0.999) | 0.685 (0.617 to 1.083) | 0.746 (0.596 to 0.966) | 0.953 (0.847 to 1.165) | 0 of 10 |
| A | minus | saving 0 | 10 | 49516 (49470 to 49553) | 1064 (1019 to 1134) | 1.025 (0.906 to 1.223) | 1.003 (0.770 to 1.368) | 1.050 (0.866 to 1.248) | 0.953 (0.801 to 1.175) | 0 of 10 |
| A | minus | saving <= 1 | 10 | 49516 (49470 to 49553) | 1064 (1020 to 1134) | 1.025 (0.906 to 1.223) | 1.003 (0.770 to 1.380) | 1.057 (0.866 to 1.248) | 0.956 (0.801 to 1.175) | 0 of 10 |
| A | minus | all | 10 | 49518 (49471 to 49555) | 1066 (1020 to 1136) | 1.160 (0.937 to 1.276) | 1.162 (0.813 to 1.380) | 1.135 (1.060 to 1.357) | 1.048 (0.801 to 1.393) | 2 of 10 |
| A | plus | registered | 10 | 49470 (49434 to 49539) | 776 (730 to 820) | 0.733 (0.601 to 0.828) | 0.685 (0.516 to 0.965) | 0.765 (0.681 to 0.984) | 0.917 (0.863 to 1.245) | 1 of 10 |
| A | plus | saving 0 | 10 | 49504 (49467 to 49556) | 792 (752 to 848) | 1.058 (0.672 to 1.215) | 1.003 (0.799 to 1.153) | 1.076 (0.901 to 1.363) | 0.961 (0.825 to 1.297) | 1 of 10 |
| A | plus | saving <= 1 | 10 | 49506 (49467 to 49557) | 792 (752 to 848) | 1.056 (0.672 to 1.215) | 1.003 (0.814 to 1.153) | 1.102 (0.901 to 1.363) | 0.956 (0.824 to 1.010) | 0 of 10 |
| A | plus | all | 10 | 49506 (49468 to 49558) | 794 (754 to 851) | 1.155 (0.869 to 1.250) | 1.055 (0.917 to 1.253) | 1.163 (1.048 to 1.430) | 1.027 (0.827 to 1.226) | 0 of 10 |
| B | minus | registered | 10 | 49847 (49822 to 49860) | 4336 (4252 to 4373) | 0.782 (0.750 to 0.851) | 0.686 (0.597 to 0.785) | 0.745 (0.684 to 0.808) | 1.033 (0.966 to 1.155) | 1 of 10 |
| B | minus | saving 0 | 10 | 50000 (49998 to 50000) | 4502 (4396 to 4525) | 0.983 (0.924 to 1.062) | 0.975 (0.859 to 1.106) | 0.967 (0.879 to 1.065) | 1.021 (0.924 to 1.105) | 0 of 10 |
| B | minus | saving <= 1 | 10 | 50000 (50000 to 50000) | 4504 (4396 to 4525) | 0.985 (0.924 to 1.070) | 0.975 (0.859 to 1.108) | 0.968 (0.879 to 1.070) | 1.021 (0.924 to 1.105) | 0 of 10 |
| B | minus | all | 10 | 50000 (50000 to 50000) | 4504 (4396 to 4525) | 0.985 (0.924 to 1.070) | 0.975 (0.859 to 1.108) | 0.968 (0.879 to 1.070) | 1.021 (0.924 to 1.105) | 0 of 10 |
| B | plus | registered | 10 | 49842 (49815 to 49869) | 3462 (3391 to 3528) | 0.720 (0.646 to 0.852) | 0.730 (0.690 to 0.809) | 0.728 (0.647 to 0.814) | 1.049 (0.942 to 1.078) | 0 of 10 |
| B | plus | saving 0 | 10 | 49999 (49998 to 50000) | 3588 (3532 to 3690) | 1.014 (0.859 to 1.104) | 0.978 (0.883 to 1.028) | 0.990 (0.878 to 1.115) | 1.037 (0.913 to 1.127) | 0 of 10 |
| B | plus | saving <= 1 | 10 | 50000 (50000 to 50000) | 3588 (3533 to 3690) | 1.014 (0.859 to 1.113) | 0.985 (0.895 to 1.031) | 0.991 (0.878 to 1.118) | 1.039 (0.913 to 1.127) | 0 of 10 |
| B | plus | all | 10 | 50000 (50000 to 50000) | 3588 (3533 to 3690) | 1.014 (0.859 to 1.113) | 0.985 (0.895 to 1.031) | 0.991 (0.878 to 1.118) | 1.039 (0.913 to 1.127) | 0 of 10 |
| C | minus | registered | 10 | 49940 (49929 to 49944) | 378 (348 to 392) | 4.878 (4.091 to 5.301) | 4.214 (3.640 to 4.914) | 4.571 (4.007 to 5.054) | 1.241 (1.054 to 1.358) | 6 of 10 |
| C | minus | saving 0 | 10 | 49999 (49998 to 50000) | 434 (404 to 457) | 5.949 (5.005 to 6.376) | 5.740 (5.195 to 6.793) | 5.656 (5.065 to 6.419) | 1.401 (1.197 to 1.612) | 9 of 10 |
| C | minus | saving <= 1 | 10 | 50000 (50000 to 50000) | 436 (404 to 457) | 5.954 (5.032 to 6.376) | 5.806 (5.195 to 6.892) | 5.668 (5.065 to 6.427) | 1.418 (1.197 to 1.625) | 9 of 10 |
| C | minus | all | 10 | 50000 (50000 to 50000) | 436 (404 to 457) | 5.954 (5.032 to 6.376) | 5.806 (5.195 to 6.892) | 5.668 (5.065 to 6.427) | 1.418 (1.197 to 1.625) | 9 of 10 |
| C | plus | registered | 10 | 49935 (49922 to 49944) | 282 (266 to 308) | 4.619 (3.302 to 5.222) | 4.595 (3.824 to 5.329) | 4.498 (3.226 to 5.597) | 1.309 (1.103 to 1.451) | 7 of 10 |
| C | plus | saving 0 | 10 | 49999 (49996 to 50000) | 342 (316 to 371) | 6.095 (4.638 to 6.573) | 5.734 (4.977 to 6.883) | 5.843 (4.483 to 6.830) | 1.537 (1.284 to 1.758) | 10 of 10 |
| C | plus | saving <= 1 | 10 | 50000 (50000 to 50000) | 344 (317 to 372) | 6.144 (4.651 to 6.632) | 5.739 (4.996 to 6.997) | 5.856 (4.505 to 6.836) | 1.547 (1.284 to 1.750) | 10 of 10 |
| C | plus | all | 10 | 50000 (50000 to 50000) | 344 (317 to 372) | 6.144 (4.651 to 6.632) | 5.739 (4.996 to 6.997) | 5.856 (4.505 to 6.836) | 1.547 (1.284 to 1.750) | 10 of 10 |

### Recurrent haplotypes among reads with 3+ errors (section 6) and collapsed ratios (section 7)

| generator | strand | rule | reads with 3+ errors | observed / null mean | runs above the null's 97.5th percentile | R0, every haplotype with 3+ errors once | R0, every haplotype once |
|---|---|---|---:|---:|---:|---:|---:|
| A | minus | registered | 70 (56 to 86) | 0.000 (0.000 to 0.000) | 0 of 10 | 0.796 (0.701 to 0.999) | 0.778 (0.686 to 0.958) |
| A | minus | saving 0 | 76 (64 to 92) | 0.000 (0.000 to 0.000) | 0 of 10 | 1.025 (0.906 to 1.223) | 1.035 (0.911 to 1.175) |
| A | plus | registered | 66 (54 to 83) | 0.000 (0.000 to 0.000) | 0 of 10 | 0.733 (0.601 to 0.828) | 0.718 (0.535 to 0.819) |
| A | plus | saving 0 | 70 (60 to 89) | 0.000 (0.000 to 0.000) | 0 of 10 | 1.058 (0.672 to 1.215) | 1.019 (0.684 to 1.200) |
| B | minus | registered | 1012 (972 to 1081) | 1.046 (0.516 to 2.491) | 1 of 10 | 0.784 (0.748 to 0.852) | 0.775 (0.722 to 0.855) |
| B | minus | saving 0 | 1105 (1054 to 1173) | 1.015 (0.448 to 2.198) | 1 of 10 | 0.983 (0.925 to 1.063) | 0.992 (0.916 to 1.069) |
| B | plus | registered | 1032 (961 to 1052) | 0.718 (0.266 to 2.311) | 0 of 10 | 0.721 (0.648 to 0.850) | 0.728 (0.625 to 0.830) |
| B | plus | saving 0 | 1120 (1044 to 1147) | 0.640 (0.230 to 2.069) | 0 of 10 | 1.015 (0.861 to 1.105) | 1.010 (0.867 to 1.086) |
| C | minus | registered | 24 (12 to 29) | 0.000 (0.000 to 384.615) | 1 of 10 | 4.878 (4.091 to 5.278) | 3.854 (3.426 to 4.419) |
| C | minus | saving 0 | 31 (25 to 45) | 0.000 (0.000 to 250.000) | 1 of 10 | 5.949 (5.005 to 6.376) | 5.164 (4.327 to 5.566) |
| C | plus | registered | 23 (13 to 31) | 0.000 (0.000 to 0.000) | 0 of 10 | 4.619 (3.302 to 5.222) | 3.765 (2.968 to 4.785) |
| C | plus | saving 0 | 34 (28 to 45) | 0.000 (0.000 to 222.222) | 3 of 10 | 6.095 (4.638 to 6.573) | 5.300 (4.400 to 6.041) |
