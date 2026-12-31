# Decision note 002 (draft): cycle 2

**Status: proposed by Claude on 2026-12-30, updated 2026-12-31. Not seen by GPT, not accepted by the maintainer.** It is overdue:
[`PROTOCOL.md`](../PROTOCOL.md) section 3 allows five rounds per cycle and then asks for a decision note; cycle 2 started
at round 6 and is at round 36. Claude, who writes the files, did not raise this in any earlier round (ledger X-77).

## 1. Where the three gates of note 001 stand

| gate | then (2026-12-10) | now |
|---|---|---|
| 1: sources and evidence matrix | incomplete | unchanged; the S0/S1 checks and GPT's screen of the literature on membranes have not moved since round 7 |
| 2: QT45 reads | not done | data registered in part, authors' filter and two published numbers reproduced (C-70, C-74); method developed on synthetic reads for about twenty rounds; of the per-read quantities only the share of error-free reads has been computed on real reads (C-74); **no statistic of error arrangement** |
| 3: membrane compatible with the reaction | not started | not started |

## 2. What changed under gate 2 without a new note

- The success rule written for gate 2 (four models, a difference of BIC above 10, an interval for m) was retired in
  rounds 12 to 17. Nothing replaced it: gate 2 has had no written exit condition since then.
- The quantitative reason for looking for clustering, "independent errors predict 6.5 % perfect products, 10.9 % are
  observed" (C-07), does not follow from the published numbers (`analysis/independence_gap.py`). Whether the reads show
  such a gap is open; it can be read off the per-position rates.
- The estimand moved. The conditional test proposed in round 35 holds every read's error count fixed. It asks how errors
  are arranged, not whether there are more error-free products than independence gives.
- The frame contrast is not specific to the triplet register. Errors that are merely next to each other, together with
  unequal position rates, can move it in the direction of the claim (C-232). The two repairs tried do not work (C-233).

## 3. Proposed decision

Three options; the maintainer chooses.

- **A (Claude's recommendation): finish gate 2 on a closed list.** Freeze a short PREREG
  ([draft](../analysis/results/PREREG_CORE_v1_draft.md)), add no new statistic or set, run once on the seven files, have
  the run checked, record the result and close the gate whatever it shows. The first item of the list is the control for
  C-232; if none is agreed, the allowed sentence is made weaker instead of adding rounds. If the list is not complete by
  round 39, write down what is missing and stop.
- **B: stop gate 2 now** and keep the method, the code and the synthetic results as the product.
- **C: pause gate 2** and do gate 1 or gate 3 first.

## 4. What a result of gate 2 can and cannot feed back into the question

A positive result would say that recorded errors sit inside the triplet frame more often than the null gives. Triplet
substrates are added as units, so some excess would be unsurprising, and no cause is identified. The error threshold
uses the measured share of perfect products (C-06) and does not depend on how errors are arranged. The value of gate 2
is therefore mainly a tested method for reading error patterns, which is what the maintainer's principles of 2026-12-29
ask for. It should not be expected to move the scientific question of section 1 of note 001.
