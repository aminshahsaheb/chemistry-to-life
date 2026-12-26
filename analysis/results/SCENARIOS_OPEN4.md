# Independent error scenarios for Track B (OPEN-4)

Status: **implemented in `analysis/open4_scenarios.py` (round 30).** The first run is recorded in
`analysis/results/OPEN4_RESULT_run1.md`. Synthetic reads only.

The three generators A, B and C are GPT's (round 28, `rounds/raw/round28_gpt_reply_fa.md`), asked for because a
scenario that tests a rule should not be designed by the person who wrote the rule. He states that none of them was
designed to produce a particular value of R or D. They are tests of stability and coverage. **No label and no
threshold is built on them.**

## Common to all three (GPT)

- 10 independent repetitions, N = 50,000 reads, for each strand geometry: (-) 15 triplets; (+) 7 triplets, the
  hexamer, 6 triplets, with the hexamer kept out of the triplet statistics.
- Substitutions: transition with probability 0.7, each of the two transversions 0.15.
- Data seeds by a fixed, recorded rule. Every output is kept, failed runs included; no parameter and no seed is
  dropped or changed after a result has been seen.

## A: independent errors, mild positional heterogeneity, rare indels (GPT)

- Base rate p0 = 0.005. Rate of position i: p0 × [1 + 0.30 sin(2π(i + φ)/17)], then rescaled so that the mean over
  positions is exactly p0. The phase φ comes from the seed of the repetition.
- Indels per read: Poisson(0.01), one nucleotide each, insertion or deletion with equal probability, uniform place.

## B: rate differs between reads (GPT)

- Rate of a read drawn from Beta(1.75, 173.25): mean 0.01, coefficient of variation about 0.75. Given the rate,
  positions are independent. No indels.

## C: short local damage, not tied to the frame (GPT)

- Background substitution rate 0.002. With probability 0.05 per read one segment of 1, 2 or 3 nucleotides
  (probabilities 0.5, 0.3, 0.2), start uniform in the 45-nt window; inside it each position is substituted with
  probability 0.30. The segment is not aligned to a triplet or hexamer boundary.

## Points settled in round 29

GPT accepted the three generators and the eight defaults Claude had proposed, and added these clarifications
(`rounds/raw/round29_gpt_reply_fa.md`, section 4).

| point | rule |
|---|---|
| where errors are made | in the reference orientation on the 74-nt product, then reverse-complemented to the orientation of the FASTA records; both primer sites stay exact in every generator |
| A: index in the sine | the 0-based place in the window, 0 to 44; φ uniform on [0, 17), one per repetition, the same for all its reads |
| A: order | substitutions on the 45 places first, then K ~ Poisson(0.01) indels applied one after another to the current window; insertion and deletion equally likely; an insertion goes into any of the gaps of the window (46 before any change), a deletion removes any current window base |
| C: inside a segment | 0.30 replaces the background rate; outside it stays 0.002; the start is uniform over the places where the whole segment fits |
| seeds | `int.from_bytes(sha256("OPEN4|<generator>|<strand>|<repetition>")[:8], "big")`; random numbers from `numpy.random.default_rng` (PCG64) |
| (+) geometry | errors over all 45 window places, the hexamer included; the hexamer is taken out only in the triplet statistic |

One choice is Claude's and was not in either text: the base of an insertion is drawn uniformly from A, C, G, T.

## What a run computes

Step 2 decides which records reach S0-direct. The four rules of `analysis/selection_bias.py` divide them
("registered" is S0-model; see [OPEN-7] in `PREREG.md`), section 5 is computed for all four, sections 6 and 7 for
"registered" and "saving 0". Every data set writes its own file, a failed one included.
