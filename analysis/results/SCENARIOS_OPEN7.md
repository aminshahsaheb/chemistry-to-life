# OPEN-7: adversarial error generators against the read rules

Status: **design registered before any run (round 31); run once, `OPEN7_RESULT_run1.md`.** The text below is unchanged since the run. The generators are GPT's, written down before he had seen any
output of them (`rounds/raw/round30_gpt_reply_fa.md`, section 4). The points his text leaves open were settled by
Claude and are marked as such; he has not seen them. Code: `analysis/open7_scenarios.py`. Synthetic reads only.

The question is what each rule for the positional matrix does when the reads carry compensating deletions and
insertions of the kinds that could look like substitutions. It is not a search for a particular value of R0.

## The generators (GPT)

All operations act on the 45-place window (reference positions 14 to 58, both strands); the two primer sites stay
exact and every read keeps 74 nt.

| arm | what a read gets |
|---|---|
| **H**: slippage in homopolymers | with probability 0.05 or 0.20, one deletion and one insertion of the same block: block length 1 or 2; deleted from a homopolymer run of the window at least as long as the block; inserted at another place of the window; places independent of triplet and hexamer boundaries |
| **L3**: three-base pair | a block of three is deleted and a block of three inserted elsewhere; in half of the cases the inserted block equals the deleted one, otherwise its letters are uniform on A, C, G, T |
| **M**: substitutions and pairs | first independent substitutions at rate 0.005 or 0.02 (0.7 transition, 0.15 each transversion); then a pair of the H or the L3 kind with probability 0.05 or 0.20 |

For every arm, both strands and every repetition: 50,000 reads; 10 repetitions; seed = first eight bytes (big-endian)
of the SHA-256 of `OPEN7|<arm>|<strand>|<repetition>`. Every run is kept, failed ones included. No parameter and no
seed changes after a result has been seen.

## Points the text leaves open, settled by Claude before the run

| point | choice |
|---|---|
| arm names (they enter the seed) | `H-p05`, `H-p20`, `L3-p05`, `L3-p20`, and `M-s005-H-p05`, `M-s005-H-p20`, `M-s005-L3-p05`, `M-s005-L3-p20`, `M-s020-H-p05`, `M-s020-H-p20`, `M-s020-L3-p05`, `M-s020-L3-p20` (12 arms) |
| probability of the pair in L3 alone | 0.05 and 0.20, as for H |
| substitutions in H and L3 | none; only M has them |
| homopolymer run | a maximal run of at least two equal bases in the **reference** window, cut at the window edge |
| choosing the block of H | block length uniform on {1, 2}; a run uniform among those long enough; the start uniform inside it; the letters removed are those the read has there |
| deletion in L3 | start uniform over the 43 possible places |
| insertion (H and L3) | uniform over the gaps of the shortened window, leaving out the gap the block came from and every gap that would give the window back unchanged |
| random numbers and their order | `numpy.random.default_rng` (PCG64), in the order the script draws them: substitutions, their kinds, which reads get a pair, then read by read |
| (+) geometry | the hexamer is taken out only in the triplet statistic, as everywhere |

## Rules and numbers

| rule | a read of 74 nt enters the matrix if |
|---|---|
| `registered` (S0-model up to v0.13) | the only optimal alignment is the position-by-position one |
| `saving 0` (proposed primary) | no gapped alignment is strictly cheaper than position by position |
| `saving <= 1` | a gapped alignment is cheaper by at most 1 |
| `all` (S0-direct) | always |

The matrix is always position by position. Reported per data set and rule: reads accepted; the share of the reads
that carry a pair and still enter; reads with tied gapped optima (`gap_tied`); R0, R1, R2 and E of section 5. Claude
adds one reference column: the same numbers over the reads that carry no pair ("truth"), which no real analysis could
know.

The alignment costs are computed for all reads of a data set at once by a second implementation inside the script; in
every data set 200 reads are also run through the pipeline's aligner, and a disagreement makes that data set fail.
