# Round 21 scale runs — synthetic only

Stand-alone GPT C++ source: `round21_scale_refit.cpp`. It does not import the repository. No real QT45 reads were analyzed. All matrices are generated synthetically.

Source SHA256: `65d649951377eba262df1d2a7603143ecadd91a13b08712b6d398aebc6fa4075`

## Independent-error runs

| Rate | N | B | K | Mean D/Null | Range | Above own 97.5th | Mean fraction of draws >= D | Total seconds |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 500,000 | 1,000 | 10 | 0.981428 | 0.917501–1.079904 | 0/10 | 0.5961 | 30.8 |
| 0.02 | 500,000 | 1,000 | 10 | 1.001697 | 0.907283–1.089753 | 0/10 | 0.4893 | 114.4 |
| 0.05 | 500,000 | 1,000 | 10 | 1.020073 | 0.876558–1.133863 | 0/10 | 0.4175 | 313.2 |

All results are synthetic. `above own 97.5th` is an empirical count over ten datasets per rate. K=10 is too small to estimate a tail rate precisely. The draw fraction is descriptive Monte Carlo output, not a confirmatory p-value.

## Seeds for independent-error runs

### Rate 0.005

**Data seeds:** 20261217, 20261318, 20261419, 20261520, 20261621, 20261722, 20261823, 20261924, 20262025, 20262126

**Null seeds:** 21261217, 21261530, 21261843, 21262156, 21262469, 21262782, 21263095, 21263408, 21263721, 21264034

### Rate 0.02

**Data seeds:** 20262217, 20262318, 20262419, 20262520, 20263621, 20263722, 20263823, 20263924, 20264025, 20264126

**Null seeds:** 21262217, 21262530, 21262843, 21262520, 21263621, 21263722, 21263823, 21263924, 21264025, 21264126

### Rate 0.05

**Data seeds:** 20264217, 20264318, 20264419, 20264520, 20264621, 20264722, 20264823, 20264924, 20265025, 20265126

**Null seeds:** 21264217, 21264318, 21264419, 21264520, 21264621, 21264722, 21264823, 21264924, 21265025, 21265126

Reproduce a row with:

```bash
./round21_scale_refit --N 500000 --K 1 --B 1000 --seed DATA_SEED --null-seed NULL_SEED --mode independent --rate RATE --threads 3
```

For the rate 0.005 batch, the exact command was:

```bash
./round21_scale_refit --N 500000 --K 10 --B 1000 --seed 20261217 --mode independent --rate 0.005 --threads 3
```

The draw seed for Null draw `b` is `splitmix64(null_seed + b)`, for `b=0..B-1`.

For the separate `K=1` runs, the program resets its `rep` and `global_index` fields to zero. The consolidated JSONL therefore adds a stable `dataset_id`; use that field plus `data_seed` and `null_seed`, not `rep`, as the run identity.

## Parity result at N=500,000

One parity matrix only: `data_seed=20265217`. Null batches used seeds: 21365217, 21365317, 21365417, 21365517, 21365617, 21365717, 21365817, 21365917, 21366017, 21366117.

`D=0.00652486745`, Null mean `0.005467034894`, Null SD `0.000387564652`, Null 97.5th percentile `0.006225128943`, ratio `1.193493`, draws at or above D `1/1000`.

This is one matrix, not ten independent parity datasets. The ten Null batches each contain 100 draws. Each batch regenerates the same matrix from the same data seed and uses a different Null seed. Within each batch, draw seeds are `splitmix64(null_seed + b)`, `b=0..99`.

The optimized C++ parity sampler uses block-factorized conditional Bernoulli sampling. Its independent cross-check is incomplete: on a separate 50,000-read parity matrix, C++ and NumPy gave identical observed D, but at B=200 their Null means differed by about 3.4 estimated Monte Carlo standard errors. A higher-B NumPy check did not finish within the execution limits. Do not treat the parity result as independently validated.

## Earlier five-entry seeds array

In `round20_parity_N50k_B1000.json`, the array `[20261218, 20261219, 20261220, 20261221, 20261222]` identifies five separate 200-draw Null batches. The data matrix was generated once with data seed `20261217`. The JSON omitted a dedicated `matrix_seed` field; that is a provenance defect.

## What was not done

- Nine additional independent parity matrices at N=500,000/B=1,000 were not run.
- No real QT45 data were analyzed.
- No repository files were changed.
- The optimized parity sampler did not pass a successful independent higher-B cross-check.
