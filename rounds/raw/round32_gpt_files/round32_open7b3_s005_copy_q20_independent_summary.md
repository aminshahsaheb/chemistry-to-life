# Independent reproduction of OPEN7-B3 arm s005-copy-q20

Synthetic reads only. No QT45 real reads used. This is an independent implementation, not a repository-code run.

## Run

- Arm: `s005-copy-q20` (`p=0.005`, copy the deleted 3-mer, `q=0.20`).
- 50,000 reads per replicate; both strands; 10 replicates per strand (20 datasets).
- New seeds: SHA-256 of `GPT-R32-INDEPENDENT|s005-copy-q20|<strand>|<rep:02d>`, first 8 bytes big-endian.
- NumPy `default_rng` (PCG64); independent Numba implementation of global Levenshtein cost and optimal-path count; exact conditional-Bernoulli pair expectation and variance DP for R0/R1/R2.
- The exact registered seed for repetition 01 was also run on both strands. The R0/E values, eligible-set sizes, paired-read counts and pair-admission fractions matched the saved OPEN7B3 JSON.
- Primer eligibility: 50,000/50,000 reads passed both exact-primer and one-mismatch candidate rules on every replicate; S1 membership equals S0 membership in this generator.

## Independent-seed results (median and range over 10 replicates)

| strand | set | share of paired reads admitted | R0 | R1 | R2 | E estimable | E |
|---|---|---:|---:|---:|---:|---:|---:|
| minus | S0-model | 0.012 (0.010–0.013) | 3.347 (3.035–3.528) | 1.937 (1.816–2.157) | 2.699 (2.457–2.917) | 10/10 | 1.362 (1.226–1.527) |
| minus | S0-anchor | 0.088 (0.081–0.091) | 5.013 (4.889–5.066) | 3.788 (3.706–3.865) | 3.863 (3.774–3.946) | 10/10 | 1.394 (1.358–1.434) |
| minus | S0-save1 | 0.176 (0.170–0.179) | 5.263 (5.212–5.349) | 4.091 (4.048–4.145) | 4.274 (4.229–4.344) | 10/10 | 1.301 (1.288–1.321) |
| minus | no-pair truth | — | 0.967 (0.752–1.303) | — | — | 7/10 | 0.008 (-1.384–3.171) |
| plus | S0-model | 0.008 (0.006–0.009) | 0.671 (0.462–0.762) | 0.644 (0.469–0.911) | 0.618 (0.530–0.804) | 0/10 | n/e |
| plus | S0-anchor | 0.075 (0.070–0.079) | 5.170 (5.095–5.246) | 3.646 (3.547–3.743) | 3.954 (3.907–4.054) | 10/10 | 1.402 (1.390–1.420) |
| plus | S0-save1 | 0.143 (0.137–0.153) | 4.769 (4.707–4.796) | 3.614 (3.552–3.715) | 4.001 (3.967–4.071) | 10/10 | 1.257 (1.230–1.267) |
| plus | no-pair truth | — | 0.976 (0.741–1.202) | — | — | 5/10 | -0.423 (-3.327–1.476) |

E is computed only under the currently registered denominator floor of 0.05; `n/e` means not estimable. Null standard errors for R0/R1/R2 are retained in the CSV.

## Exact registered-seed spot reproduction

| strand | set | N | pair reads | pair admission | R0 | R1 | R2 | E |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| minus | S0-model | 40213 | 9899 | 0.013941 | 3.421762664503 | 2.153695513918 | 2.949799888558 | 1.242057032988 |
| minus | S0-anchor | 40937 | 9899 | 0.084453 | 4.846151487645 | 3.659176926506 | 3.801280830326 | 1.372997468161 |
| plus | S0-model | 40168 | 9891 | 0.007583 | 0.745205415960 | 0.974023064564 | 0.765747488449 | n/e |
| plus | S0-anchor | 40884 | 9891 | 0.078354 | 5.284370867315 | 3.712517391495 | 4.014011378386 | 1.421484636070 |

The exact-seed match validates the independent implementation against the saved first-repetition results: counts, pair-admission fractions, R0 and E match to floating-point precision. The independent-seed ranges show the same qualitative result: anchor admits substantially more boundary pairs and yields R0 around 5.0–5.2 and E around 1.39–1.42, while the strict set behaves very differently across strands.
