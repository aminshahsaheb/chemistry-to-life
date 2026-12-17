# Round 20: independent D-refit simulation results

All inputs are synthetic. The independent C++ implementation does not import the repository code.

## Method

- Independent homogeneous Bernoulli error matrices: 40 datasets total, 10 at each per-position error rate.
- Each dataset: N=20,000 reads, 45 positions, 15 triplets; B=1,000 refit-null draws.
- Fixed-k sampler: propose a uniform k-subset; accept with probability product(w_j) / max(w)^k. This gives the exact conditional law proportional to product(w_j).
- In each refit draw, site rates are re-estimated from simulated rows. For k=1 rows, positions are sampled from w/sum(w); k=0 rows add no errors. E_ab is recomputed.
- D uses population SD (ddof=0) and pseudocount 0.5.

## Independent errors

| Per-position error rate | Mean D/null mean | Range of 10 ratios | Ratios > 1 | D above Null 97.5th percentile | Mean fraction of Null draws ≥ D |
|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.998 | 0.746–1.209 | 6/10 | 0/10 | 0.483 |
| 0.010 | 1.010 | 0.837–1.200 | 6/10 | 1/10 | 0.456 |
| 0.020 | 1.011 | 0.903–1.103 | 5/10 | 0/10 | 0.452 |
| 0.050 | 1.038 | 0.877–1.138 | 8/10 | 1/10 | 0.332 |

## Pairwise-balanced parity profile

One independent implementation run: N=50,000, B=1,000, one parity-generated matrix (15 latent triplet flags with even parity; hot rate 0.15, cold rate 0.005).

- D = 0.019593
- Null mean = 0.017293
- D / Null mean = 1.133
- Null 97.5th percentile = 0.019680
- Null draws at or above D = 34/1000 (3.4%)

The ratio reproduces the 1.12–1.16 range in the v0.5 pilot. In this single matrix D did not exceed the 97.5th percentile. This is not a replication study over multiple parity datasets.

## Interpretation and limits

The 40 independent datasets show that the ratio varies across datasets and rates. A ratio above 1 does not by itself indicate a structure. Across the 40 datasets, 2 datasets (one at 1% and one at 5%) had D above their own Monte Carlo 97.5th percentile. This is 5% in this small run. The number of outer datasets is 10 per rate, so this does not provide a precise estimate of a 2.5% false-exceedance rate. The mean ratios stay close to 1, but their ranges are wide, especially at 0.5%.

The results are synthetic. N=20,000 is smaller than the earlier N=50,000 pilot. The parity result is a separate N=50,000 run. These tests do not validate the statistic on QT45 reads and do not identify a biological mechanism.

## Reproduction

Compile the independent C++ source:

```bash
g++ -O3 -std=c++17 -march=native round20_independent_refit_fast.cpp -o round20_independent_refit_fast
```

The runs were split to fit the execution limit:

```bash
# First 33 complete rows
./round20_independent_refit_fast --N 20000 --K 10 --B 1000 --seed 20261217
# Fourth 5% replicate (global index 33)
./round20_independent_refit_fast --N 20000 --K 1 --B 1000 --rate 0.05 --seed 20264550
# Final six 5% replicates
./round20_independent_refit_fast --N 20000 --K 6 --B 1000 --rate 0.05 --seed 20264651
```

The row-level output and data/null seeds are in `round20_independent_40xB1000_N20k_summary.json` and `round20_independent_40xB1000_N20k_rows.jsonl`.

Independent NumPy reference implementation: `round20_independent_refit_null.py`.
