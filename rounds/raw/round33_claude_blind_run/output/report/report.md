# Track B, gate 2: read-level report

Every number describes reads. Independent molecules cannot be identified, so nothing here is evidence about molecules, and no statement about a mechanism follows. No pattern label is used and no p-value.
The full tables are in `tables.tsv`. Archive sha256 `23641c8f00e00a7c3d66287844a2bae639c3d00e8a881dd8af8960e6cb5d8514`.

## Reads per file and set

Each share is of D1, the records of the file.

| file | D1 | D2 | S0-direct | without D2-repeat | S0-model | S0-anchor | S0-save1 | S1 | S1-anchor | S2 | S2 no-merge |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 21 (67.7 %) | 20 (64.5 %) | 23 (74.2 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTminusby5TU_def | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 21 (67.7 %) | 20 (64.5 %) | 23 (74.2 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTminusbyQT_NNN | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 21 (67.7 %) | 20 (64.5 %) | 23 (74.2 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTminusbyQT_def | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 21 (67.7 %) | 20 (64.5 %) | 23 (74.2 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTplusby5TU_def | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 14 (45.2 %) | 20 (64.5 %) | 21 (67.7 %) | 17 (54.8 %) | 23 (74.2 %) | 20 (64.5 %) | 19 (61.3 %) |
| QTplusby5TU_defhex | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 14 (45.2 %) | 20 (64.5 %) | 21 (67.7 %) | 17 (54.8 %) | 23 (74.2 %) | 20 (64.5 %) | 19 (61.3 %) |
| QTplusbyQT_defhex | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 14 (45.2 %) | 20 (64.5 %) | 21 (67.7 %) | 17 (54.8 %) | 23 (74.2 %) | 20 (64.5 %) | 19 (61.3 %) |

S0-model and S1 keep a read only if every optimal alignment is the position-by-position one. S0-anchor and S1-anchor also keep a read whose gapped optima only tie with it; the position-by-position alignment is then a choice of coordinates, not a finding about the molecule. S0-save1 also keeps the reads in which a gap saves one unit. The choice of a primary set is open (PREREG, OPEN-7).

D2 reads that are not in S0-direct (invalid records) or not in the sets built on it, by reason, and the reads of the anchored sets that have a tied gapped alignment:

| file | invalid record | primer repeat | S0-model: indel or ambiguous | S0-model: overflow | S0-anchor: gap cheaper | S0-save1: cheaper by 2+ | gap-tied in S0-anchor | gap-tied in S1-anchor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | 1 | 1 | 7 | 0 | 4 | 3 | 3 (15.0 %) | 3 (13.0 %) |
| QTminusby5TU_def | 1 | 1 | 7 | 0 | 4 | 3 | 3 (15.0 %) | 3 (13.0 %) |
| QTminusbyQT_NNN | 1 | 1 | 7 | 0 | 4 | 3 | 3 (15.0 %) | 3 (13.0 %) |
| QTminusbyQT_def | 1 | 1 | 7 | 0 | 4 | 3 | 3 (15.0 %) | 3 (13.0 %) |
| QTplusby5TU_def | 1 | 1 | 10 | 0 | 4 | 3 | 6 (30.0 %) | 6 (26.1 %) |
| QTplusby5TU_defhex | 1 | 1 | 10 | 0 | 4 | 3 | 6 (30.0 %) | 6 (26.1 %) |
| QTplusbyQT_defhex | 1 | 1 | 10 | 0 | 4 | 3 | 6 (30.0 %) | 6 (26.1 %) |

## S2, indel-tolerant (description only, in no statistic)

Usable: all optimal alignments form one class. Window only: the optima agree on the events at the window positions, whatever they do elsewhere.

| file | reach the aligner | overflow | usable | usable only by merge moves | window only | boundary-sensitive | window event in some alignment | in every alignment |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | 26 | 0 | 23 | 1 | 23 | 2 | 22 | 22 |
| QTminusby5TU_def | 26 | 0 | 23 | 1 | 23 | 2 | 22 | 22 |
| QTminusbyQT_NNN | 26 | 0 | 23 | 1 | 23 | 2 | 22 | 22 |
| QTminusbyQT_def | 26 | 0 | 23 | 1 | 23 | 2 | 22 | 22 |
| QTplusby5TU_def | 26 | 0 | 20 | 1 | 20 | 0 | 19 | 19 |
| QTplusby5TU_defhex | 26 | 0 | 20 | 1 | 20 | 0 | 19 | 19 |
| QTplusbyQT_defhex | 26 | 0 | 20 | 1 | 20 | 0 | 19 | 19 |

## Within-triplet statistic (section 5)

Null standard errors and nulls treat reads as independent. D is a number, not a test.

| file | set | N | reads with 2+ errors | R0 | R1 | R2 | E | D | D / refit null | D / fixed null | G |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | S0-direct | 25 | 20 | 2.233 | 2.061 | 2.236 | 0.998 | 1.024 | 2.342 | 1.802 | 0.831 |
| QTminusby5TU_NNN | S0-direct-norepeat | 24 | 20 | 2.216 | 2.056 | 2.239 | 0.982 | 1.025 | 2.337 | 1.801 | 0.842 |
| QTminusby5TU_NNN | S0-model | 17 | 13 | 1.214 | 1.041 | 0.000 | NOT ESTIMABLE | 0.368 | 2.851 | 1.893 | 1.720 |
| QTminusby5TU_NNN | S0-anchor | 20 | 16 | 1.605 | 1.175 | 1.286 | 2.116 | 0.453 | 2.334 | 1.689 | 0.749 |
| QTminusby5TU_NNN | S0-save1 | 21 | 17 | 1.566 | 1.125 | 1.348 | 1.626 | 0.441 | 2.261 | 1.634 | 0.780 |
| QTminusby5TU_NNN | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTminusby5TU_NNN | S1-anchor | 23 | 16 | 1.692 | 1.197 | 1.252 | 2.743 | 0.456 | 2.272 | 1.684 | 0.660 |
| QTminusby5TU_def | S0-direct | 25 | 20 | 2.233 | 2.061 | 2.236 | 0.998 | 1.024 | 2.342 | 1.802 | 0.831 |
| QTminusby5TU_def | S0-direct-norepeat | 24 | 20 | 2.216 | 2.056 | 2.239 | 0.982 | 1.025 | 2.337 | 1.801 | 0.842 |
| QTminusby5TU_def | S0-model | 17 | 13 | 1.214 | 1.041 | 0.000 | NOT ESTIMABLE | 0.368 | 2.851 | 1.893 | 1.720 |
| QTminusby5TU_def | S0-anchor | 20 | 16 | 1.605 | 1.175 | 1.286 | 2.116 | 0.453 | 2.334 | 1.689 | 0.749 |
| QTminusby5TU_def | S0-save1 | 21 | 17 | 1.566 | 1.125 | 1.348 | 1.626 | 0.441 | 2.261 | 1.634 | 0.780 |
| QTminusby5TU_def | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTminusby5TU_def | S1-anchor | 23 | 16 | 1.692 | 1.197 | 1.252 | 2.743 | 0.456 | 2.272 | 1.684 | 0.660 |
| QTminusbyQT_NNN | S0-direct | 25 | 20 | 2.233 | 2.061 | 2.236 | 0.998 | 1.024 | 2.342 | 1.802 | 0.831 |
| QTminusbyQT_NNN | S0-direct-norepeat | 24 | 20 | 2.216 | 2.056 | 2.239 | 0.982 | 1.025 | 2.337 | 1.801 | 0.842 |
| QTminusbyQT_NNN | S0-model | 17 | 13 | 1.214 | 1.041 | 0.000 | NOT ESTIMABLE | 0.368 | 2.851 | 1.893 | 1.720 |
| QTminusbyQT_NNN | S0-anchor | 20 | 16 | 1.605 | 1.175 | 1.286 | 2.116 | 0.453 | 2.334 | 1.689 | 0.749 |
| QTminusbyQT_NNN | S0-save1 | 21 | 17 | 1.566 | 1.125 | 1.348 | 1.626 | 0.441 | 2.261 | 1.634 | 0.780 |
| QTminusbyQT_NNN | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTminusbyQT_NNN | S1-anchor | 23 | 16 | 1.692 | 1.197 | 1.252 | 2.743 | 0.456 | 2.272 | 1.684 | 0.660 |
| QTminusbyQT_def | S0-direct | 25 | 20 | 2.233 | 2.061 | 2.236 | 0.998 | 1.024 | 2.342 | 1.802 | 0.831 |
| QTminusbyQT_def | S0-direct-norepeat | 24 | 20 | 2.216 | 2.056 | 2.239 | 0.982 | 1.025 | 2.337 | 1.801 | 0.842 |
| QTminusbyQT_def | S0-model | 17 | 13 | 1.214 | 1.041 | 0.000 | NOT ESTIMABLE | 0.368 | 2.851 | 1.893 | 1.720 |
| QTminusbyQT_def | S0-anchor | 20 | 16 | 1.605 | 1.175 | 1.286 | 2.116 | 0.453 | 2.334 | 1.689 | 0.749 |
| QTminusbyQT_def | S0-save1 | 21 | 17 | 1.566 | 1.125 | 1.348 | 1.626 | 0.441 | 2.261 | 1.634 | 0.780 |
| QTminusbyQT_def | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTminusbyQT_def | S1-anchor | 23 | 16 | 1.692 | 1.197 | 1.252 | 2.743 | 0.456 | 2.272 | 1.684 | 0.660 |
| QTplusby5TU_def | S0-direct | 25 | 19 | 2.262 | 1.979 | 2.379 | 0.915 | 1.088 | 2.551 | 2.089 | 0.862 |
| QTplusby5TU_def | S0-direct-norepeat | 24 | 19 | 2.247 | 1.975 | 2.384 | 0.901 | 1.089 | 2.633 | 2.088 | 0.873 |
| QTplusby5TU_def | S0-model | 14 | 10 | 1.250 | 0.815 | 0.000 | NOT ESTIMABLE | 0.411 | 2.617 | 1.762 | 1.647 |
| QTplusby5TU_def | S0-anchor | 20 | 15 | 1.477 | 1.102 | 0.796 | 4.681 | 0.491 | 2.535 | 1.806 | 1.029 |
| QTplusby5TU_def | S0-save1 | 21 | 16 | 1.607 | 1.302 | 1.234 | 2.007 | 0.545 | 2.407 | 1.755 | 0.898 |
| QTplusby5TU_def | S1 | 17 | 10 | 1.318 | 0.801 | 0.000 | NOT ESTIMABLE | 0.412 | 2.487 | 1.754 | 1.298 |
| QTplusby5TU_def | S1-anchor | 23 | 15 | 1.549 | 1.117 | 0.774 | 4.681 | 0.494 | 2.426 | 1.804 | 0.899 |
| QTplusby5TU_defhex | S0-direct | 25 | 19 | 2.262 | 1.979 | 2.379 | 0.915 | 1.088 | 2.551 | 2.089 | 0.862 |
| QTplusby5TU_defhex | S0-direct-norepeat | 24 | 19 | 2.247 | 1.975 | 2.384 | 0.901 | 1.089 | 2.633 | 2.088 | 0.873 |
| QTplusby5TU_defhex | S0-model | 14 | 10 | 1.250 | 0.815 | 0.000 | NOT ESTIMABLE | 0.411 | 2.617 | 1.762 | 1.647 |
| QTplusby5TU_defhex | S0-anchor | 20 | 15 | 1.477 | 1.102 | 0.796 | 4.681 | 0.491 | 2.535 | 1.806 | 1.029 |
| QTplusby5TU_defhex | S0-save1 | 21 | 16 | 1.607 | 1.302 | 1.234 | 2.007 | 0.545 | 2.407 | 1.755 | 0.898 |
| QTplusby5TU_defhex | S1 | 17 | 10 | 1.318 | 0.801 | 0.000 | NOT ESTIMABLE | 0.412 | 2.487 | 1.754 | 1.298 |
| QTplusby5TU_defhex | S1-anchor | 23 | 15 | 1.549 | 1.117 | 0.774 | 4.681 | 0.494 | 2.426 | 1.804 | 0.899 |
| QTplusbyQT_defhex | S0-direct | 25 | 19 | 2.262 | 1.979 | 2.379 | 0.915 | 1.088 | 2.551 | 2.089 | 0.862 |
| QTplusbyQT_defhex | S0-direct-norepeat | 24 | 19 | 2.247 | 1.975 | 2.384 | 0.901 | 1.089 | 2.633 | 2.088 | 0.873 |
| QTplusbyQT_defhex | S0-model | 14 | 10 | 1.250 | 0.815 | 0.000 | NOT ESTIMABLE | 0.411 | 2.617 | 1.762 | 1.647 |
| QTplusbyQT_defhex | S0-anchor | 20 | 15 | 1.477 | 1.102 | 0.796 | 4.681 | 0.491 | 2.535 | 1.806 | 1.029 |
| QTplusbyQT_defhex | S0-save1 | 21 | 16 | 1.607 | 1.302 | 1.234 | 2.007 | 0.545 | 2.407 | 1.755 | 0.898 |
| QTplusbyQT_defhex | S1 | 17 | 10 | 1.318 | 0.801 | 0.000 | NOT ESTIMABLE | 0.412 | 2.487 | 1.754 | 1.298 |
| QTplusbyQT_defhex | S1-anchor | 23 | 15 | 1.549 | 1.117 | 0.774 | 4.681 | 0.494 | 2.426 | 1.804 | 0.899 |

## Recurrent error haplotypes among reads with 3+ errors (section 6)

The value is the excess recurrence relative to the specified pooled-site conditional null.

| file | set | reads | observed | null mean | observed / null | null 2.5 % | null 97.5 % |
|---|---|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusby5TU_NNN | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusby5TU_NNN | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusby5TU_NNN | S0-anchor | 8 | 7 | 0.1 | 51.395 | 0.0 | 2.0 |
| QTminusby5TU_NNN | S0-save1 | 9 | 7 | 0.1 | 51.095 | 0.0 | 2.0 |
| QTminusby5TU_NNN | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTminusby5TU_NNN | S1-anchor | 8 | 7 | 0.1 | 53.030 | 0.0 | 2.0 |
| QTminusby5TU_def | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusby5TU_def | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusby5TU_def | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusby5TU_def | S0-anchor | 8 | 7 | 0.1 | 51.395 | 0.0 | 2.0 |
| QTminusby5TU_def | S0-save1 | 9 | 7 | 0.1 | 51.095 | 0.0 | 2.0 |
| QTminusby5TU_def | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTminusby5TU_def | S1-anchor | 8 | 7 | 0.1 | 53.030 | 0.0 | 2.0 |
| QTminusbyQT_NNN | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusbyQT_NNN | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusbyQT_NNN | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusbyQT_NNN | S0-anchor | 8 | 7 | 0.1 | 51.395 | 0.0 | 2.0 |
| QTminusbyQT_NNN | S0-save1 | 9 | 7 | 0.1 | 51.095 | 0.0 | 2.0 |
| QTminusbyQT_NNN | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTminusbyQT_NNN | S1-anchor | 8 | 7 | 0.1 | 53.030 | 0.0 | 2.0 |
| QTminusbyQT_def | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusbyQT_def | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusbyQT_def | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusbyQT_def | S0-anchor | 8 | 7 | 0.1 | 51.395 | 0.0 | 2.0 |
| QTminusbyQT_def | S0-save1 | 9 | 7 | 0.1 | 51.095 | 0.0 | 2.0 |
| QTminusbyQT_def | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTminusbyQT_def | S1-anchor | 8 | 7 | 0.1 | 53.030 | 0.0 | 2.0 |
| QTplusby5TU_def | S0-direct | 12 | 7 | 0.0 | 388.889 | 0.0 | 0.0 |
| QTplusby5TU_def | S0-direct-norepeat | 12 | 7 | 0.0 | 437.500 | 0.0 | 0.0 |
| QTplusby5TU_def | S0-model | 5 | 5 | 0.1 | 83.893 | 0.0 | 2.0 |
| QTplusby5TU_def | S0-anchor | 8 | 7 | 0.1 | 51.395 | 0.0 | 2.0 |
| QTplusby5TU_def | S0-save1 | 9 | 7 | 0.2 | 42.683 | 0.0 | 2.0 |
| QTplusby5TU_def | S1 | 5 | 5 | 0.0 | 104.167 | 0.0 | 0.0 |
| QTplusby5TU_def | S1-anchor | 8 | 7 | 0.1 | 53.030 | 0.0 | 2.0 |
| QTplusby5TU_defhex | S0-direct | 12 | 7 | 0.0 | 388.889 | 0.0 | 0.0 |
| QTplusby5TU_defhex | S0-direct-norepeat | 12 | 7 | 0.0 | 437.500 | 0.0 | 0.0 |
| QTplusby5TU_defhex | S0-model | 5 | 5 | 0.1 | 83.893 | 0.0 | 2.0 |
| QTplusby5TU_defhex | S0-anchor | 8 | 7 | 0.1 | 51.395 | 0.0 | 2.0 |
| QTplusby5TU_defhex | S0-save1 | 9 | 7 | 0.2 | 42.683 | 0.0 | 2.0 |
| QTplusby5TU_defhex | S1 | 5 | 5 | 0.0 | 104.167 | 0.0 | 0.0 |
| QTplusby5TU_defhex | S1-anchor | 8 | 7 | 0.1 | 53.030 | 0.0 | 2.0 |
| QTplusbyQT_defhex | S0-direct | 12 | 7 | 0.0 | 388.889 | 0.0 | 0.0 |
| QTplusbyQT_defhex | S0-direct-norepeat | 12 | 7 | 0.0 | 437.500 | 0.0 | 0.0 |
| QTplusbyQT_defhex | S0-model | 5 | 5 | 0.1 | 83.893 | 0.0 | 2.0 |
| QTplusbyQT_defhex | S0-anchor | 8 | 7 | 0.1 | 51.395 | 0.0 | 2.0 |
| QTplusbyQT_defhex | S0-save1 | 9 | 7 | 0.2 | 42.683 | 0.0 | 2.0 |
| QTplusbyQT_defhex | S1 | 5 | 5 | 0.0 | 104.167 | 0.0 | 0.0 |
| QTplusbyQT_defhex | S1-anchor | 8 | 7 | 0.1 | 53.030 | 0.0 | 2.0 |

## Ratios on collapsed sets (section 7, ratios only)

| file | set | A: N | R0 | R1 | R2 | B: N | R0 | R1 | R2 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusby5TU_NNN | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusby5TU_NNN | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusby5TU_NNN | S0-anchor | 16 | 1.697 | 1.183 | 2.010 | 15 | 1.798 | 1.252 | 1.806 |
| QTminusby5TU_NNN | S0-save1 | 17 | 1.619 | 1.136 | 1.928 | 16 | 1.711 | 1.192 | 1.745 |
| QTminusby5TU_NNN | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTminusby5TU_NNN | S1-anchor | 19 | 1.788 | 1.198 | 1.948 | 18 | 1.896 | 1.275 | 1.776 |
| QTminusby5TU_def | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusby5TU_def | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusby5TU_def | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusby5TU_def | S0-anchor | 16 | 1.697 | 1.183 | 2.010 | 15 | 1.798 | 1.252 | 1.806 |
| QTminusby5TU_def | S0-save1 | 17 | 1.619 | 1.136 | 1.928 | 16 | 1.711 | 1.192 | 1.745 |
| QTminusby5TU_def | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTminusby5TU_def | S1-anchor | 19 | 1.788 | 1.198 | 1.948 | 18 | 1.896 | 1.275 | 1.776 |
| QTminusbyQT_NNN | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusbyQT_NNN | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusbyQT_NNN | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusbyQT_NNN | S0-anchor | 16 | 1.697 | 1.183 | 2.010 | 15 | 1.798 | 1.252 | 1.806 |
| QTminusbyQT_NNN | S0-save1 | 17 | 1.619 | 1.136 | 1.928 | 16 | 1.711 | 1.192 | 1.745 |
| QTminusbyQT_NNN | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTminusbyQT_NNN | S1-anchor | 19 | 1.788 | 1.198 | 1.948 | 18 | 1.896 | 1.275 | 1.776 |
| QTminusbyQT_def | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusbyQT_def | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusbyQT_def | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusbyQT_def | S0-anchor | 16 | 1.697 | 1.183 | 2.010 | 15 | 1.798 | 1.252 | 1.806 |
| QTminusbyQT_def | S0-save1 | 17 | 1.619 | 1.136 | 1.928 | 16 | 1.711 | 1.192 | 1.745 |
| QTminusbyQT_def | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTminusbyQT_def | S1-anchor | 19 | 1.788 | 1.198 | 1.948 | 18 | 1.896 | 1.275 | 1.776 |
| QTplusby5TU_def | S0-direct | 21 | 2.287 | 2.053 | 2.555 | 20 | 2.303 | 2.071 | 2.508 |
| QTplusby5TU_def | S0-direct-norepeat | 20 | 2.277 | 2.052 | 2.558 | 19 | 2.295 | 2.069 | 2.510 |
| QTplusby5TU_def | S0-model | 11 | 1.068 | 0.556 | 0.000 | 10 | 1.073 | 0.595 | 0.000 |
| QTplusby5TU_def | S0-anchor | 16 | 1.489 | 1.081 | 1.227 | 15 | 1.560 | 1.139 | 1.104 |
| QTplusby5TU_def | S0-save1 | 17 | 1.686 | 1.398 | 1.890 | 16 | 1.783 | 1.477 | 1.710 |
| QTplusby5TU_def | S1 | 14 | 1.127 | 0.531 | 0.000 | 13 | 1.131 | 0.573 | 0.000 |
| QTplusby5TU_def | S1-anchor | 19 | 1.559 | 1.089 | 1.188 | 18 | 1.634 | 1.153 | 1.084 |
| QTplusby5TU_defhex | S0-direct | 21 | 2.287 | 2.053 | 2.555 | 20 | 2.303 | 2.071 | 2.508 |
| QTplusby5TU_defhex | S0-direct-norepeat | 20 | 2.277 | 2.052 | 2.558 | 19 | 2.295 | 2.069 | 2.510 |
| QTplusby5TU_defhex | S0-model | 11 | 1.068 | 0.556 | 0.000 | 10 | 1.073 | 0.595 | 0.000 |
| QTplusby5TU_defhex | S0-anchor | 16 | 1.489 | 1.081 | 1.227 | 15 | 1.560 | 1.139 | 1.104 |
| QTplusby5TU_defhex | S0-save1 | 17 | 1.686 | 1.398 | 1.890 | 16 | 1.783 | 1.477 | 1.710 |
| QTplusby5TU_defhex | S1 | 14 | 1.127 | 0.531 | 0.000 | 13 | 1.131 | 0.573 | 0.000 |
| QTplusby5TU_defhex | S1-anchor | 19 | 1.559 | 1.089 | 1.188 | 18 | 1.634 | 1.153 | 1.084 |
| QTplusbyQT_defhex | S0-direct | 21 | 2.287 | 2.053 | 2.555 | 20 | 2.303 | 2.071 | 2.508 |
| QTplusbyQT_defhex | S0-direct-norepeat | 20 | 2.277 | 2.052 | 2.558 | 19 | 2.295 | 2.069 | 2.510 |
| QTplusbyQT_defhex | S0-model | 11 | 1.068 | 0.556 | 0.000 | 10 | 1.073 | 0.595 | 0.000 |
| QTplusbyQT_defhex | S0-anchor | 16 | 1.489 | 1.081 | 1.227 | 15 | 1.560 | 1.139 | 1.104 |
| QTplusbyQT_defhex | S0-save1 | 17 | 1.686 | 1.398 | 1.890 | 16 | 1.783 | 1.477 | 1.710 |
| QTplusbyQT_defhex | S1 | 14 | 1.127 | 0.531 | 0.000 | 13 | 1.131 | 0.573 | 0.000 |
| QTplusbyQT_defhex | S1-anchor | 19 | 1.559 | 1.089 | 1.188 | 18 | 1.634 | 1.153 | 1.084 |

Robustness values (section 9), the hexamer report of the (+) strand and the multiplicity distributions are in `statistics.json` and `tables.tsv`.
