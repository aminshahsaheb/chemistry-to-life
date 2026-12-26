# OPEN7-B3: three-letter pairs at triplet-block boundaries

Status: **design registered before any run (round 32).** The generator is GPT's, written down before he had seen any
output of it (`rounds/raw/round31_gpt_reply_fa.md`, section 3). The points his text leaves open were settled by
Claude and are marked as such; he has not seen them. Code: `analysis/open7b3_scenarios.py`. Synthetic reads only.

The question: when three letters are deleted from one triplet block and three letters are inserted at the boundary of
another block, can the rules that fill the positional matrix be led to a high R0, or to a high frame contrast E? The
first run of OPEN-7 did not test pairs placed on block boundaries (`OPEN7_RESULT_run1.md`).

## The generator (GPT)

| step | what happens |
|---|---|
| start | a 74-nt read equal to the reference of its strand; window [13, 58) (0-based, half-open) |
| blocks | (-): the 15 triplet blocks of the statistic; (+): its 13 triplet blocks; the hexamer [34, 40) is never a deletion or insertion site |
| substitutions | first, independently at each of the 45 window places with probability p = 0, 0.005 or 0.02 (0.7 transition, 0.15 each transversion) |
| pair | then with probability q = 0.05 or 0.20, at most one per read |
| blocks of the pair | donor and receiver uniform over the ordered pairs of blocks whose indices differ by at least 2 |
| deletion | the three letters of the donor block |
| insertion | three letters in front of the receiver block (its 5' boundary); the boundary moves with the deletion when the deletion lies before it |
| letters inserted | arm `copy`: the three letters just deleted from this read; arm `random`: uniform over the 64 strings |
| end | every read has 74 nt; a data set that fails is kept as a failure, never dropped in silence |

12 arms (3 values of p, 2 kinds of insert, 2 values of q), both strands, 10 repetitions of 50,000 reads: 240 data
sets. Seed: first eight bytes (big-endian) of the SHA-256 of `OPEN7-B3|<arm>|<strand>|<repetition:02d>`;
`numpy.random.default_rng` (PCG64). No parameter and no seed changes after a result has been seen.

## Points the text leaves open, settled by Claude before the run

| point | choice |
|---|---|
| arm names (they enter the seed) | `s000`, `s005`, `s020` (substitution rate in thousandths), then `copy` or `random`, then `q05` or `q20`; for example `s005-copy-q20` |
| random numbers and their order | substitution places (n x 45 uniforms, only when p > 0), their kinds, which reads get a pair, then read by read: one integer for the block pair, three integers for the letters in arm `random` |
| list of block pairs | ordered (donor, receiver) index pairs in lexicographic order: 182 on (-), 132 on (+) |
| hexamer on (+) | a pair whose blocks lie on both sides shifts the letters through the hexamer by three; the hexamer is still neither site, and it is taken out in the triplet statistic as everywhere |
| a pair that changes nothing | it happens when the moved letters give the same string; the draw is not repeated; such reads are counted |
| primer sites | exact and untouched. The conditions of S0 and S1 on the sites are read from each record with the functions of step 2, so S1 is computed and not assumed; on these reads it cannot differ from S0 |
| alignment costs | the vectorised second implementation of the first OPEN-7 run; in every data set 250 records also go through `classify()` of step 2, and one disagreement fails the data set |

## What is reported

| item | definition |
|---|---|
| sets | S0-model, S0-anchor, S0-save1, S1, S1-anchor (asked by GPT) and S0-direct, which has no alignment rule (added by Claude) |
| pair reads admitted | count and share, per set |
| tied reads | members of a set with saving 0 and more than one optimal alignment (none by definition in S0-model and S1); for S0-save1 also the members in which a gap saves one unit |
| statistics | N, reads with at least two errors, R0, R1, R2, E and D exactly as in section 5 of the PREREG (E only if max(R1, R2) - 1 >= 0.05; D without null draws) |
| reference without pairs | the same statistics over **all** reads that carry no pair, with no rule applied; and (added by Claude) over the members of each set that carry no pair, which separates what the pairs do from what the rule's selection does |
| by distance (added by Claude) | the pair reads admitted by the distance of the two blocks: 2, or 3 and more |
| summaries | every data set; per arm and strand the median and the range over the repetitions |

## Expectation, written before the run

Claude: pairs of this kind change whole blocks. I expect them to raise R0 in the sets that admit them and also to
raise E above 1, most at p = 0, because a shifted frame cuts the changed blocks apart. If that happens, E does not
protect against this kind of pair. I also expect the strict rule to admit some of them: two blocks at distance 2 that
differ in few letters give fewer mismatches than a deletion plus an insertion cost. No threshold is attached to either
expectation.
