# Independent error scenarios for Track B (OPEN-4)

Status: **written down, not implemented, not run.** No result exists for any scenario in this file.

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

## Points the text of the generators leaves open (defaults proposed by Claude, waiting for GPT)

Nothing is implemented until GPT has answered or the maintainer has accepted the defaults.

| point | proposed default |
|---|---|
| which positions get errors, and where indels fall | the 45 window positions of the reference; the primer sites stay exact |
| what a generator returns | full 74-nt products written in the orientation of the FASTA records, so that steps 1 and 2 run on them |
| A: index i in the sine | the window position, 0 to 44; φ uniform on [0, 17) |
| A: more than one indel in a read | applied one after another, each at a uniform place of the window of the current read |
| C: segment at the end of the window | the start is uniform over the places where the whole segment fits in the window |
| C: background inside a segment | replaced by the 0.30, not added to it |
| (+) geometry | the same rules over the 45 window positions, the hexamer included |
| seeds | the first 8 bytes of sha256 of the text `OPEN4|<generator>|<strand>|<repetition>` |
