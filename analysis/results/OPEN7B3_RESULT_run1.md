# OPEN7-B3, run 1: three-letter pairs at triplet-block boundaries

Synthetic reads only. Nothing here is about real QT45 reads, and no label or threshold is built on it.

| item | value |
|---|---|
| design | [`SCENARIOS_OPEN7B3.md`](SCENARIOS_OPEN7B3.md) (generator: GPT; open points: Claude), committed before the run |
| code | commit `10584c4f794ece5051d2b8f247fccf4d2154f91b`, clean checkout, isolated mode (`open7b3_run1/run_report_1.json`) |
| command | `python3 -I analysis/open7b3_scenarios.py run --out analysis/results/open7b3_run1 --jobs 2` |
| run by | Claude, 2026-12-27 |
| data | 12 arms, 2 strands, 10 repetitions, 50,000 reads each: 240 data sets, none failed; 250 records of each also through `classify()` of step 2, without a disagreement |
| all numbers | [`open7b3_run1_summary.md`](open7b3_run1_summary.md) (median and range per arm and strand); one JSON file per data set in `open7b3_run1/` |

## Result

Each cell is the range of the per-arm medians over the two kinds of insert and the two strands.

| p | q | set | pair reads admitted | R0 | E | D |
|---|---|---|---:|---:|---:|---:|
| 0 | 0.05 | S0-model | 0.004 to 0.015 | 0.00 to 3.95 | 1.00 to 1.30 (3 of 4) | 0.098 to 1.105 |
| 0 | 0.05 | S0-anchor | 0.068 to 0.091 | 4.21 to 5.77 | 1.38 to 1.66 | 1.848 to 2.187 |
| 0 | 0.20 | S0-model | 0.004 to 0.016 | 0.00 to 4.46 | 1.00 to 1.33 (3 of 4) | 0.094 to 1.697 |
| 0 | 0.20 | S0-anchor | 0.063 to 0.088 | 4.28 to 6.19 | 1.39 to 1.69 | 2.347 to 2.847 |
| 0.005 | 0.05 | S0-model | 0.004 to 0.017 | 0.61 to 1.90 | 1.45 to 1.95 (3 of 4) | 0.338 to 0.389 |
| 0.005 | 0.05 | S0-anchor | 0.066 to 0.086 | 4.05 to 4.49 | 1.31 to 1.45 | 0.716 to 0.824 |
| 0.005 | 0.05 | reads without a pair | 0 | 0.94 to 1.11 | -0.30 to 1.45 | 0.295 to 0.324 |
| 0.005 | 0.20 | S0-model | 0.005 to 0.015 | 0.56 to 3.97 | 1.33 to 1.92 (3 of 4) | 0.394 to 0.620 |
| 0.005 | 0.20 | S0-anchor | 0.065 to 0.089 | 4.97 to 5.81 | 1.39 to 1.49 | 1.023 to 1.081 |
| 0.005 | 0.20 | reads without a pair | 0 | 0.94 to 1.05 | -0.19 to 0.75 | 0.326 to 0.361 |
| 0.02 | 0.05 | S0-model | 0.004 to 0.016 | 0.73 to 0.88 | n/e | 0.080 to 0.092 |
| 0.02 | 0.05 | S0-anchor | 0.068 to 0.091 | 1.46 to 1.60 | 1.29 to 1.47 | 0.138 to 0.193 |
| 0.02 | 0.05 | reads without a pair | 0 | 0.99 to 1.01 | -0.52 to 0.93 | 0.073 to 0.080 |
| 0.02 | 0.20 | S0-model | 0.005 to 0.016 | 0.70 to 1.17 | n/e | 0.094 to 0.142 |
| 0.02 | 0.20 | S0-anchor | 0.068 to 0.089 | 2.51 to 2.63 | 1.34 to 1.43 | 0.346 to 0.416 |
| 0.02 | 0.20 | reads without a pair | 0 | 0.99 to 1.01 | -0.25 to 0.63 | 0.081 to 0.083 |

p: substitution rate; q: share of reads with a pair. "(3 of 4)": one of the four cells has no estimable E.

## What the run shows (Claude's reading; the second analyst has not seen it)

1. **E is raised by these pairs.** Under S0-anchor the median E of every arm and strand lies between 1.29 and 1.69
   (single data sets 1.13 to 1.73). A planted whole triplet gives about 3.3 (`SELECTION_BIAS_round30.txt`), independent
   errors give no excess. So the frame contrast does not protect against this kind of pair. In the first OPEN-7 run,
   with pairs placed without regard to the blocks, E stayed between 0.69 and 1.15: that result does not carry over.
2. **The admitted pairs are nearly all neighbours but one.** At distance 2 (one block in between) S0-anchor admits
   about 33 to 47 per cent of the pair reads, at distance 3 or more about 1 to 3 per cent.
3. **The strict rule is not safe.** It admits 2 to 11 per cent of the pair reads at distance 2. At p = 0.005 its median
   R0 reaches 3.97 and its median E 1.95; single data sets reach E = 4.0, while the reads without a pair give R0
   between 0.69 and 1.37. The sign of what it does depends on the sequence: R0 = 0.00 on (+) in the `copy` arms at
   p = 0.
4. **S0-direct, which applies no alignment rule,** gives R0 1.66 to 1.78 and E 1.01 to 1.20 in every arm.
5. **D is raised as well** in the sets that admit the pairs: under S0-anchor 0.35 to 0.42 against 0.08 for the reads
   without a pair at p = 0.02 and q = 0.20. A planted whole triplet leaves D small (PREREG section 5, calibration
   table). D was not compared with its null here.

The expectation written before the run held for R0 and E in S0-anchor and for the strict rule admitting some pairs.
"Most at p = 0" holds on (+) only. The size of the effect in the strict rule at p = 0.005 was not expected.

## Post hoc readings (formed after the numbers were seen; `open7b3_run1_posthoc.txt`, `analysis/open7b3_posthoc.py`)

1. **Agreement of the two co-primary sets is not a safeguard.** S0-model and S0-anchor both show R0 above 1.5 with E
   above 1 in 44 of 80 data sets at p = 0 and in 49 of 80 at p = 0.005, where the pairs made the whole excess. At
   p = 0.02 in none, because E of S0-model is not estimable there.
2. **The registered condition for E lets noise through.** Over the reads without a pair (independent errors, about
   40,000 to 47,500 reads) at p = 0.005, E is estimable in 34 of 80 data sets and lies between -2.46 and 1.97. The null
   standard errors of R1 and R2 there are 0.14 to 0.17, about three times the floor of 0.05 that the denominator has to
   pass.

## What this does not show

- How often such pairs occur in real reads. The rates q = 0.05 and 0.20 are stress values, not estimates.
- That the pattern seen in any real read set would be caused by pairs.
- Anything about pairs of other sizes or pairs not placed on block boundaries (the first OPEN-7 run covers some).
- The "reads without a pair" reference exists only in a simulation: in real data the pairs cannot be removed, because
  two substitutions and a deletion with an insertion can give the same read.
