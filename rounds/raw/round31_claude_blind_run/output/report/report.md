# Track B, gate 2: read-level report

Every number describes reads. Independent molecules cannot be identified, so nothing here is evidence about molecules, and no statement about a mechanism follows. No pattern label is used and no p-value.
The full tables are in `tables.tsv`. Archive sha256 `23641c8f00e00a7c3d66287844a2bae639c3d00e8a881dd8af8960e6cb5d8514`.

## Reads per file and set

Each share is of D1, the records of the file.

| file | D1 | D2 | S0-direct | without D2-repeat | S0-model | S1 | S2 | S2 no-merge |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTminusby5TU_def | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTminusbyQT_NNN | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTminusbyQT_def | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 17 (54.8 %) | 20 (64.5 %) | 23 (74.2 %) | 22 (71.0 %) |
| QTplusby5TU_def | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 14 (45.2 %) | 17 (54.8 %) | 20 (64.5 %) | 19 (61.3 %) |
| QTplusby5TU_defhex | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 14 (45.2 %) | 17 (54.8 %) | 20 (64.5 %) | 19 (61.3 %) |
| QTplusbyQT_defhex | 31 | 26 (83.9 %) | 25 (80.6 %) | 24 (77.4 %) | 14 (45.2 %) | 17 (54.8 %) | 20 (64.5 %) | 19 (61.3 %) |

D2 reads that are not in S0-direct (invalid records) or not in S0-model, by reason:

| file | invalid record | primer repeat | internal indel or ambiguous | overflow |
|---|---:|---:|---:|---:|
| QTminusby5TU_NNN | 1 | 1 | 7 | 0 |
| QTminusby5TU_def | 1 | 1 | 7 | 0 |
| QTminusbyQT_NNN | 1 | 1 | 7 | 0 |
| QTminusbyQT_def | 1 | 1 | 7 | 0 |
| QTplusby5TU_def | 1 | 1 | 10 | 0 |
| QTplusby5TU_defhex | 1 | 1 | 10 | 0 |
| QTplusbyQT_defhex | 1 | 1 | 10 | 0 |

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
| QTminusby5TU_NNN | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTminusby5TU_def | S0-direct | 25 | 20 | 2.233 | 2.061 | 2.236 | 0.998 | 1.024 | 2.342 | 1.802 | 0.831 |
| QTminusby5TU_def | S0-direct-norepeat | 24 | 20 | 2.216 | 2.056 | 2.239 | 0.982 | 1.025 | 2.337 | 1.801 | 0.842 |
| QTminusby5TU_def | S0-model | 17 | 13 | 1.214 | 1.041 | 0.000 | NOT ESTIMABLE | 0.368 | 2.851 | 1.893 | 1.720 |
| QTminusby5TU_def | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTminusbyQT_NNN | S0-direct | 25 | 20 | 2.233 | 2.061 | 2.236 | 0.998 | 1.024 | 2.342 | 1.802 | 0.831 |
| QTminusbyQT_NNN | S0-direct-norepeat | 24 | 20 | 2.216 | 2.056 | 2.239 | 0.982 | 1.025 | 2.337 | 1.801 | 0.842 |
| QTminusbyQT_NNN | S0-model | 17 | 13 | 1.214 | 1.041 | 0.000 | NOT ESTIMABLE | 0.368 | 2.851 | 1.893 | 1.720 |
| QTminusbyQT_NNN | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTminusbyQT_def | S0-direct | 25 | 20 | 2.233 | 2.061 | 2.236 | 0.998 | 1.024 | 2.342 | 1.802 | 0.831 |
| QTminusbyQT_def | S0-direct-norepeat | 24 | 20 | 2.216 | 2.056 | 2.239 | 0.982 | 1.025 | 2.337 | 1.801 | 0.842 |
| QTminusbyQT_def | S0-model | 17 | 13 | 1.214 | 1.041 | 0.000 | NOT ESTIMABLE | 0.368 | 2.851 | 1.893 | 1.720 |
| QTminusbyQT_def | S1 | 20 | 13 | 1.284 | 1.047 | 0.000 | NOT ESTIMABLE | 0.370 | 2.695 | 1.892 | 1.303 |
| QTplusby5TU_def | S0-direct | 25 | 19 | 2.262 | 1.979 | 2.379 | 0.915 | 1.088 | 2.551 | 2.089 | 0.862 |
| QTplusby5TU_def | S0-direct-norepeat | 24 | 19 | 2.247 | 1.975 | 2.384 | 0.901 | 1.089 | 2.633 | 2.088 | 0.873 |
| QTplusby5TU_def | S0-model | 14 | 10 | 1.250 | 0.815 | 0.000 | NOT ESTIMABLE | 0.411 | 2.617 | 1.762 | 1.647 |
| QTplusby5TU_def | S1 | 17 | 10 | 1.318 | 0.801 | 0.000 | NOT ESTIMABLE | 0.412 | 2.487 | 1.754 | 1.298 |
| QTplusby5TU_defhex | S0-direct | 25 | 19 | 2.262 | 1.979 | 2.379 | 0.915 | 1.088 | 2.551 | 2.089 | 0.862 |
| QTplusby5TU_defhex | S0-direct-norepeat | 24 | 19 | 2.247 | 1.975 | 2.384 | 0.901 | 1.089 | 2.633 | 2.088 | 0.873 |
| QTplusby5TU_defhex | S0-model | 14 | 10 | 1.250 | 0.815 | 0.000 | NOT ESTIMABLE | 0.411 | 2.617 | 1.762 | 1.647 |
| QTplusby5TU_defhex | S1 | 17 | 10 | 1.318 | 0.801 | 0.000 | NOT ESTIMABLE | 0.412 | 2.487 | 1.754 | 1.298 |
| QTplusbyQT_defhex | S0-direct | 25 | 19 | 2.262 | 1.979 | 2.379 | 0.915 | 1.088 | 2.551 | 2.089 | 0.862 |
| QTplusbyQT_defhex | S0-direct-norepeat | 24 | 19 | 2.247 | 1.975 | 2.384 | 0.901 | 1.089 | 2.633 | 2.088 | 0.873 |
| QTplusbyQT_defhex | S0-model | 14 | 10 | 1.250 | 0.815 | 0.000 | NOT ESTIMABLE | 0.411 | 2.617 | 1.762 | 1.647 |
| QTplusbyQT_defhex | S1 | 17 | 10 | 1.318 | 0.801 | 0.000 | NOT ESTIMABLE | 0.412 | 2.487 | 1.754 | 1.298 |

## Recurrent error haplotypes among reads with 3+ errors (section 6)

The value is the excess recurrence relative to the specified pooled-site conditional null.

| file | set | reads | observed | null mean | observed / null | null 2.5 % | null 97.5 % |
|---|---|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusby5TU_NNN | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusby5TU_NNN | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusby5TU_NNN | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTminusby5TU_def | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusby5TU_def | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusby5TU_def | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusby5TU_def | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTminusbyQT_NNN | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusbyQT_NNN | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusbyQT_NNN | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusbyQT_NNN | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTminusbyQT_def | S0-direct | 12 | 7 | 0.0 | 500.000 | 0.0 | 0.0 |
| QTminusbyQT_def | S0-direct-norepeat | 12 | 7 | 0.0 | 583.333 | 0.0 | 0.0 |
| QTminusbyQT_def | S0-model | 7 | 7 | 0.2 | 31.993 | 0.0 | 2.0 |
| QTminusbyQT_def | S1 | 7 | 7 | 0.2 | 42.945 | 0.0 | 2.0 |
| QTplusby5TU_def | S0-direct | 12 | 7 | 0.0 | 388.889 | 0.0 | 0.0 |
| QTplusby5TU_def | S0-direct-norepeat | 12 | 7 | 0.0 | 437.500 | 0.0 | 0.0 |
| QTplusby5TU_def | S0-model | 5 | 5 | 0.1 | 83.893 | 0.0 | 2.0 |
| QTplusby5TU_def | S1 | 5 | 5 | 0.0 | 104.167 | 0.0 | 0.0 |
| QTplusby5TU_defhex | S0-direct | 12 | 7 | 0.0 | 388.889 | 0.0 | 0.0 |
| QTplusby5TU_defhex | S0-direct-norepeat | 12 | 7 | 0.0 | 437.500 | 0.0 | 0.0 |
| QTplusby5TU_defhex | S0-model | 5 | 5 | 0.1 | 83.893 | 0.0 | 2.0 |
| QTplusby5TU_defhex | S1 | 5 | 5 | 0.0 | 104.167 | 0.0 | 0.0 |
| QTplusbyQT_defhex | S0-direct | 12 | 7 | 0.0 | 388.889 | 0.0 | 0.0 |
| QTplusbyQT_defhex | S0-direct-norepeat | 12 | 7 | 0.0 | 437.500 | 0.0 | 0.0 |
| QTplusbyQT_defhex | S0-model | 5 | 5 | 0.1 | 83.893 | 0.0 | 2.0 |
| QTplusbyQT_defhex | S1 | 5 | 5 | 0.0 | 104.167 | 0.0 | 0.0 |

## Ratios on collapsed sets (section 7, ratios only)

| file | set | A: N | R0 | R1 | R2 | B: N | R0 | R1 | R2 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| QTminusby5TU_NNN | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusby5TU_NNN | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusby5TU_NNN | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusby5TU_NNN | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTminusby5TU_def | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusby5TU_def | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusby5TU_def | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusby5TU_def | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTminusbyQT_NNN | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusbyQT_NNN | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusbyQT_NNN | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusbyQT_NNN | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTminusbyQT_def | S0-direct | 21 | 2.225 | 2.133 | 2.380 | 20 | 2.243 | 2.154 | 2.342 |
| QTminusbyQT_def | S0-direct-norepeat | 20 | 2.215 | 2.130 | 2.382 | 19 | 2.233 | 2.150 | 2.343 |
| QTminusbyQT_def | S0-model | 13 | 1.103 | 0.970 | 0.000 | 12 | 1.124 | 1.012 | 0.000 |
| QTminusbyQT_def | S1 | 16 | 1.164 | 0.956 | 0.000 | 15 | 1.189 | 1.005 | 0.000 |
| QTplusby5TU_def | S0-direct | 21 | 2.287 | 2.053 | 2.555 | 20 | 2.303 | 2.071 | 2.508 |
| QTplusby5TU_def | S0-direct-norepeat | 20 | 2.277 | 2.052 | 2.558 | 19 | 2.295 | 2.069 | 2.510 |
| QTplusby5TU_def | S0-model | 11 | 1.068 | 0.556 | 0.000 | 10 | 1.073 | 0.595 | 0.000 |
| QTplusby5TU_def | S1 | 14 | 1.127 | 0.531 | 0.000 | 13 | 1.131 | 0.573 | 0.000 |
| QTplusby5TU_defhex | S0-direct | 21 | 2.287 | 2.053 | 2.555 | 20 | 2.303 | 2.071 | 2.508 |
| QTplusby5TU_defhex | S0-direct-norepeat | 20 | 2.277 | 2.052 | 2.558 | 19 | 2.295 | 2.069 | 2.510 |
| QTplusby5TU_defhex | S0-model | 11 | 1.068 | 0.556 | 0.000 | 10 | 1.073 | 0.595 | 0.000 |
| QTplusby5TU_defhex | S1 | 14 | 1.127 | 0.531 | 0.000 | 13 | 1.131 | 0.573 | 0.000 |
| QTplusbyQT_defhex | S0-direct | 21 | 2.287 | 2.053 | 2.555 | 20 | 2.303 | 2.071 | 2.508 |
| QTplusbyQT_defhex | S0-direct-norepeat | 20 | 2.277 | 2.052 | 2.558 | 19 | 2.295 | 2.069 | 2.510 |
| QTplusbyQT_defhex | S0-model | 11 | 1.068 | 0.556 | 0.000 | 10 | 1.073 | 0.595 | 0.000 |
| QTplusbyQT_defhex | S1 | 14 | 1.127 | 0.531 | 0.000 | 13 | 1.131 | 0.573 | 0.000 |

Robustness values (section 9), the hexamer report of the (+) strand and the multiplicity distributions are in `statistics.json` and `tables.tsv`.
