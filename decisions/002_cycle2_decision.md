# Decision note 002: cycle 2, closing gate 2

**Status: accepted.** Proposed by Claude on 2026-12-30. GPT recommends option A, with conditions (reply to the round-36
message, [`rounds/raw/round36_gpt_reply_fa.md`](../rounds/raw/round36_gpt_reply_fa.md)). **The human maintainer chose A on
2027-01-01** (answer to a choice between A, B and C in the chat); whether he read this note in full is not recorded.

The note is overdue: [`PROTOCOL.md`](../PROTOCOL.md) section 3 allows five rounds per cycle and then asks for one. Cycle 2
started at round 6 and was at round 36 when it was drafted. Claude, who writes the files, did not raise this in any
earlier round (ledger X-77). What follows is an **exceptional closing package of cycle 2**, not a new cycle.

## 1. Where the three gates of note 001 stand

| gate | then (2026-12-10) | now |
|---|---|---|
| 1: sources and evidence matrix | incomplete | unchanged; the S0/S1 checks and GPT's screen of the literature on membranes have not moved since round 7 |
| 2: QT45 reads | not done | data registered in part, authors' filter and two published numbers reproduced (C-70, C-74); method developed on synthetic reads for about thirty rounds; of the per-read quantities only the share of error-free reads has been computed on real reads (C-74); **no statistic of error arrangement** |
| 3: membrane compatible with the reaction | not started | not started |

## 2. What changed under gate 2 without a new note

- The success rule written for gate 2 (four models, a difference of BIC above 10, an interval for m) was retired in
  rounds 12 to 17. Nothing replaced it: gate 2 has had no written exit condition since then.
- The quantitative reason for looking for clustering, "independent errors predict 6.5 % perfect products, 10.9 % are
  observed" (C-07), does not follow from the published numbers (`analysis/independence_gap.py`). Both analysts accept
  this.
- The estimand moved. The conditional test holds every read's error count fixed. It asks how errors are arranged, not
  whether there are more error-free products than independence gives.
- The frame contrast is not specific to the triplet register. Errors that are merely next to each other, together with
  unequal position rates, can move it in the direction of the claim (C-232). The two repairs tried do not work (C-233),
  and neither analyst has a control that does (C-240).

## 3. The options that were offered

- **A: finish gate 2 on a closed list.** Chosen.
- B: stop gate 2 now and keep the method, the code and the synthetic results as the product.
- C: pause gate 2 and do gate 1 or gate 3 first.

## 4. The closed list

No new statistic and no new read set. [`PREREG_CORE_v1_draft.md`](../analysis/results/PREREG_CORE_v1_draft.md) section 9
is the list; in short:

1. The weaker sentence for a positive file, in place of a control for close errors.
2. The conditional test as a pipeline step, with the two repairs of the kernel, `NOT ESTIMABLE`, Holm over seven files
   and the report; hexamer held on (+); 999 draws; the share of error-free reads against independence as description
   only; one end-to-end run on the synthetic archive.
3. A check of set memberships and deterministic numbers by the analyst who did not write the step.
4. Size and power of exactly this rule in one file.
5. The maintainer's approval, which is the freeze.

**Limit:** the list is finished by the message of round 39 (Claude's numbering), or what is missing is written down and
gate 2 stops. After the freeze: one run on the seven files by the maintainer, a check of that run, the result recorded and
the gate closed, whatever it shows. A later objection is written down as a limit of the result, not as a new round.

## 5. What a result of gate 2 can and cannot feed back into the question

A positive result would say that recorded errors in the selected reads give a larger contrast for the registered frame
than the conditional null does. It would not say that this is specific to triplets, and it would identify no cause.
Triplet substrates are added as units, so some excess would be unsurprising. The error threshold uses the measured share
of perfect products (C-06) and does not depend on how errors are arranged. The value of gate 2 is therefore mainly a
tested method for reading error patterns, which is what the maintainer's principles of 2026-12-29 ask for. It should not
be expected to move the scientific question of section 1 of note 001.
