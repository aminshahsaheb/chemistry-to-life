# PREREG core, gate 2, Track B: proposal for a short version 1.0

**Status: DRAFT (Claude, 2026-12-30, updated 2027-01-01). Not frozen.** GPT reviewed the rule and the wording in his
reply to the round-36 message; the additions of 2027-01-01 he has not seen. The maintainer chose to finish gate 2 on a
closed list ([decision note 002](../../decisions/002_cycle2_decision.md)); he has not approved this text. It replaces nothing yet: [`PREREG.md`](PREREG.md) (draft v0.17) stays the registered draft.** It exists because v0.17 has grown to a
history of 18 drafts in which the decision rule can no longer be read in one place, and because the conditional test of
rounds 35 and 36 is not in it. If both analysts and the maintainer accept it, it becomes the frozen text and v0.17 is
kept as the record of how it came about.

## 1. Questions

Read level only. No statement about molecules, mechanisms or dependence follows from either.

- **Primary (tested).** Given each read's number of errors and the number of each (position, letter) in the selected
  reads: are there more error pairs inside the registered triplet frame than inside frames shifted by one or two
  positions, relative to what the conditional null gives?
- **Secondary (described, not tested), E1.** Is the share of reads with no substitution among the 45 window positions
  what the product of (1 - rate) over those positions gives? The primary test cannot see this, because it holds each
  read's number of errors fixed. Reported for **S0-direct** (D2 reads compared position by position; D2 itself has no
  error table, PREREG v0.17 section 3) and for **S0-anchor**: N, the observed share, the 45 rates (not clipped), the product, and the
  difference in percentage points. It is labelled "descriptive, not a test of independence" and enters no choice and no
  decision. It is not reported on S0-model: on synthetic reads with independent positions the difference there is
  -0.66 to -0.44 points from the choice of reads alone, against -0.04 to -0.01 on the other two (C-238). A positive difference is no evidence of dependence between positions: a read factor alone
  gives +3.4 to +5.4 points. Computed in the one run after the freeze (open: D-22).

## 2. Data and sets

The seven files of `processed_self`, one at a time, never pooled. D2 = the authors' filter. Two co-primary sets,
defined as in PREREG v0.17 section 3: **S0-model** and **S0-anchor**. S0-direct, S0-save1, S1 and S1-anchor give R0, R1,
R2 only, as description. S2 stays descriptive.

## 3. Statistic

Definitions, per set and state. **Positions:** window positions 1 to 45 are product positions 14 to 58; the product is the
reverse complement of the read. **Statistic columns:** all 45 on (-); on (+) the 39 outside the hexamer (window positions
22 to 27), which form two segments, 1 to 21 and 28 to 45. **Rates:** q_j is the share of the set's reads with a
substitution in column j, clipped to [1e-6, 0.999]; w_j = q_j / (1 - q_j). k_r is the number of substitutions of read r
in the statistic columns. **Frame f:** blocks of three consecutive columns starting f columns into each segment; a column
in no full block forms no pair. **Observed:** the sum over reads of the number of substitution pairs inside a block.
**Expected:** the sum over reads of E(pairs inside blocks | k_r) when a read's k_r columns are a set drawn with
probability proportional to the product of their w_j (`analysis/within_triplet_test.py`).

**Statistic.** R_f = observed / expected, for f = 0, 1, 2. For each state of the chain below, D_f = R_f / (mean of R_f
over all states), C' = D_0 - max(D_1, D_2), and for each set Z = (C' - mean) / SD over all states. File statistic
T = max(Z of S0-model, Z of S0-anchor). No condition is applied inside the statistic.

**NOT ESTIMABLE.** A file has no test if, in either set, the set is empty, some R_f is not a finite number in some state,
the mean of some R_f over the states is 0, or the SD of C' is 0. It is reported as `NOT ESTIMABLE` with the reason, and it
stays in the family of seven with p = 1. Without this rule the round-36 code returns the smallest possible p (C-237).

## 4. Null and p-value

Null: substitutions independent between positions; the odds may differ between positions and letters and be multiplied
by a factor of the read. Test: one chain per file on the S0-anchor reads; symmetric swaps of two substitutions between
two reads that keep every read's count, every (position, letter) count and every read inside S0-anchor; the hexamer
columns of (+) are held; parallel construction of Besag and Clifford; S0-model is read off every state. p = (1 + number
of draws with T at or above the observed T) / (B + 1), with B = 999, proposals per leg L = 2 x (movable substitutions),
seeds fixed in the freeze commit.

Reported for mixing, per file: the share of proposals that **change the matrix** (an exchange of two equal letters at one
position is not counted, C-236) and, averaged over the draws, the share of substitutions that sit at a (read, position)
where the observed matrix has none.

## 5. Decision

Seven p-values, one per file, Holm at 0.05. The direction is read on the observed matrix after the test: D_0 > 1 and
C' > 0. When the adjusted p is at most 0.05:

| direction holds in | the file is written as |
|---|---|
| both sets | **positive** |
| exactly one set | **depends on the read rule, inconclusive** |
| neither set | **not in the direction of the claim** |

No further numerical rule for a difference between the sets.

## 6. What is reported for every file, positive or not

N of each set; R0, R1, R2; D and C'; Z of each set; p and adjusted p; **size**, for each frame and set: (observed
within-block pairs - their mean over the draws) x 10,000 / N; the identical-read diagnostic (pairs of identical reads among those with at least four
substitutions, against the draws); per-position rates, E1 of section 1, and errors per read against the Poisson-binomial law.

**Two boundary warnings, each its own line:** B_1 and B_2, the observed number of error pairs one and two positions apart
in the product, both in statistic columns, that do not lie in one triplet of the registered frame, over the mean of that number across the draws. Errors
inside a triplet cannot create such pairs; errors that are merely close to each other can. They are description and no
condition. **Their silence does not show that a result is specific to the frame:** dependence at distance 3 or more was
not tried, and two read classes can move C' in the claim direction while both stay silent (C-239).

At the sizes of these files a planted share of a fraction of one percent is already detected on synthetic reads, so a
small p says little by itself. The size line is part of the result.

## 7. The only sentence a positive file allows

> In the selected reads of this file, the contrast between the registered triplet frame and the two shifted frames was
> larger than in matrices drawn under the conditional null: independent substitutions, with each read's error count and
> each position's letter counts held fixed (Holm-adjusted p = ... for the two read sets jointly; the direction holds in
> each; within-frame pairs over the null mean: ... per 10,000 reads). This is a statistical pattern in the errors recorded
> in reads. The test does not separate it from neighbouring errors combined with unequal position rates, from
> unrecognised classes of reads, or from repeated reads of one molecule, and it says nothing about a molecular or
> biological mechanism.

Printed beside it, every time: compensating deletion and insertion pairs; other templates or chimeras; RT, PCR and
sequencing.

**Not allowed:** dependence within a triplet, a mechanism specific to triplets, clustering of errors on molecules.

Why it is this weak: on synthetic reads, errors that are only next to each other move C' in the direction of the claim
for about a third of random position profiles, neither repair tried removes this (C-232, C-233), and no control for it is
agreed (C-240).

## 8. Not claimed

Molecules, mechanisms, dependence, clustering, specificity to the frame, a share of molecules, and any conclusion from C-07: the comparison
0.941^45 = 6.5 % against 10.9 % does not test independence (`analysis/independence_gap.py`).

## 9. Closed list before the freeze

| # | item | state on 2027-01-01 |
|---|---|---|
| 0 | a control for close errors, or a weaker sentence | decided: the weaker sentence of section 7 |
| 1 | GPT reviews the compiled kernel (`rounds/raw/round35_claude_checks/conditional_engine.c`, `rounds/raw/round36_claude_checks/rule_engine.c`) | done by reading (reply to round 36): no fault found in selection, statistic or symmetry of the moves; two changes asked for, both in item 2: count only moves that change the matrix; check the size of the site table and every allocation |
| 2 | the test and sections 3 to 6 enter the pipeline as `analysis/track_b_04_conditional.py` with its kernel and tests, and one end-to-end run on the synthetic archive | open (Claude, round 38) |
| 3 | the analyst who did not write item 2 checks set memberships and every number that does not depend on the draws | open (GPT, after item 2) |
| 4 | size and power of exactly this rule in one file; the power figures of round 36 stay labelled preliminary | open (Claude) |
| 5 | the maintainer's approval | open |

After the freeze nothing is added. A later objection is written down as a limit of the result. If the list is not done by
the message of round 39, what is missing is written down and gate 2 stops (decision note 002).

## 10. Exit of gate 2

One run on the real files by the maintainer; an analyst who did not write the path checks set memberships and headline
numbers; the result is recorded and gate 2 is closed, whatever it shows.
