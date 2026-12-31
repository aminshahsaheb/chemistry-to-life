# PREREG core, gate 2, Track B: proposal for a short version 1.0

**Status: PROPOSAL by Claude (2026-12-30, updated 2026-12-31). Not reviewed by GPT, not accepted by the maintainer, not
frozen. It replaces nothing yet: [`PREREG.md`](PREREG.md) (draft v0.17) stays the registered draft.** It exists because v0.17 has grown to a
history of 18 drafts in which the decision rule can no longer be read in one place, and because the conditional test of
rounds 35 and 36 is not in it. If both analysts and the maintainer accept it, it becomes the frozen text and v0.17 is
kept as the record of how it came about.

## 1. Questions

Read level only. No statement about molecules, mechanisms or dependence follows from either.

- **Primary (tested).** Given each read's number of errors and the number of each (position, letter) in the selected
  reads: are there more error pairs inside the registered triplet frame than inside frames shifted by one or two
  positions, relative to what the conditional null gives?
- **Secondary (described, not tested).** Are the share of error-free reads and the distribution of errors per read what
  independent positions with the observed per-position rates would give? The primary test cannot see this, because it
  holds each read's number of errors fixed. It is the question behind C-07, which is now disputed (see section 8).

## 2. Data and sets

The seven files of `processed_self`, one at a time, never pooled. D2 = the authors' filter. Two co-primary sets,
defined as in PREREG v0.17 section 3: **S0-model** and **S0-anchor**. S0-direct, S0-save1, S1 and S1-anchor give R0, R1,
R2 only, as description. S2 stays descriptive.

## 3. Statistic

For frame f = 0, 1, 2: R_f = observed / expected number of error pairs inside blocks, given every read's error count
(PREREG v0.17 section 5; (+) on the 39 triplet columns). For each state of the chain below, D_f = R_f / (mean of R_f over
all states), C' = D_0 - max(D_1, D_2), and for each set Z = (C' - mean) / SD over all states. File statistic
T = max(Z of S0-model, Z of S0-anchor). No condition is applied inside the statistic.

## 4. Null and p-value

Null: substitutions independent between positions; the odds may differ between positions and letters and be multiplied
by a factor of the read. Test: one chain per file on the S0-anchor reads; symmetric swaps of two substitutions between
two reads that keep every read's count, every (position, letter) count and every read inside S0-anchor; the hexamer
columns of (+) are held; parallel construction of Besag and Clifford; S0-model is read off every state. p = (1 + number
of draws with T at or above the observed T) / (B + 1), with B = 999, proposals per leg L = 2 x (movable substitutions),
seeds fixed in the freeze commit.

## 5. Decision

Seven p-values, one per file, Holm at 0.05. A file is **positive** when its adjusted p is at most 0.05 and, in **both**
sets, D_0 > 1 and C' > 0. If the adjusted p passes and the two sets differ in that direction, the result is written as
**depends on the read rule, inconclusive**. No further numerical rule for a difference between the sets.

## 6. What is reported for every file, positive or not

N of each set; R0, R1, R2; D and C'; Z of each set; p and adjusted p; **size**: (observed - expected) within-block pairs
per 10,000 reads for each frame; the identical-read diagnostic (pairs of identical reads among those with at least four
substitutions, against the draws) and the design effect it suggests; per-position rates, share of error-free reads
against the product of (1 - rate), and errors per read against the Poisson-binomial law; observed over null for adjacent
pairs and for pairs two apart that lie **across** the boundaries of the registered frame (errors inside a triplet cannot
raise these; errors that are merely close to each other can).

At the sizes of these files a planted share of a fraction of one percent is already detected on synthetic reads, so a
small p says little by itself. The size line is part of the result.

## 7. The only sentence a positive file allows

> In the selected reads of this file, pairs of recorded substitutions fall inside the registered triplet frame more often
> than inside shifted frames, beyond what independent positions give once each read's error count and each position's
> letter counts are held fixed (Holm-adjusted p = ...; excess of ... pairs per 10,000 reads). This is a property of the
> final reads and does not identify its cause.

Printed beside it, every time: copies of one molecule (no molecule identifier exists); compensating deletion and
insertion pairs; classes of reads with different position profiles; other templates or chimeras; RT, PCR and sequencing;
**errors that are merely close to each other, without any triplet register, when the position rates are unequal.**

**Open (round 36, C-232, C-233).** The last item is not a remote case: on synthetic reads such errors move C' in the
direction of the claim for about a third of random position profiles, and neither repair tried removes it. Before a
freeze, either a control is agreed or the sentence is made weaker.

## 8. Not claimed

Molecules, mechanisms, dependence, clustering, a share of molecules, and any conclusion from C-07: the comparison
0.941^45 = 6.5 % against 10.9 % does not test independence (`analysis/independence_gap.py`).

## 9. Closed list before the freeze

0. The question under section 7 is decided: a control for close errors, or a weaker sentence.
1. GPT reviews the compiled kernel (`rounds/raw/round35_claude_checks/conditional_engine.c`,
   `rounds/raw/round36_claude_checks/rule_engine.c`).
2. The test and section 6 enter the pipeline as `analysis/track_b_04_conditional.py` with tests, and one end-to-end run
   on the synthetic archive.
3. Size and power tables for exactly this rule, in one file.
4. The maintainer's approval.

After the freeze nothing is added. A later objection is written down as a limit of the result.

## 10. Exit of gate 2

One run on the real files by the maintainer; an analyst who did not write the path checks set memberships and headline
numbers; the result is recorded and gate 2 is closed, whatever it shows.
