# Round 37: checks on GPT's reply to the round-36 message

The reply is in [`../round36_gpt_reply_fa.md`](../round36_gpt_reply_fa.md), its program in
[`../round36_gpt_files/`](../round36_gpt_files/); both were committed unchanged (`4c9c38d`) before anything here ran.
Synthetic reads and exact formulas only; no real read. These are checks of statements in a reply: no prediction was
committed before them.

| Program and output | Question | Result |
|---|---|---|
| GPT's reproducer, on both engines | Is a swap that changes nothing counted as accepted? | Yes: 5,031 of 10,000 steps counted, matrix unchanged, in `swap_chain` and in `swap_full` |
| `counter_fix.py` | How large is it on synthetic sets, and what do two repairs do? | 0.8 to 3.7 % of the counted moves. Not counting them leaves the final matrices bit-identical for the same seed; skipping the move (GPT's line) gives another trajectory. No program of rounds 35 or 36 reads the count |
| `degenerate.py` | What does the round-36 decision code do when there is no test? | `proposed()` returns p = 0.001, the smallest possible, for identical states, an empty set and a frame without pairs. The direction condition still refuses the claim, but in Holm such a p would loosen the thresholds of the other files |
| `e1_selection.py` | Does the choice of reads move E1 under independence? | E1 over all reads -0.03 to -0.01 points, on `S0-anchor` -0.04 to -0.03, on `S0-model` -0.66 to -0.44. A read factor of spread 0.5, with positions independent inside every read: +3.4 to +5.4 points |
| `boundary.py` | When are GPT's two boundary warnings silent? | Large-sample values: with both distances never for the five adjacency mechanisms; distance 1 alone always for `distance2`; 59 to 78 % of the two-class profiles that move C' in the claim direction raise neither warning |

The reproducer, from the repository root (gcc 13.3.0):

    gcc -O2 -std=c11 -o noop35 rounds/raw/round35_claude_checks/conditional_engine.c rounds/raw/round36_gpt_files/round37_c_noop_acceptance_repro.c
    gcc -O2 -std=c11 -mpopcnt -DTEST_RULE_ENGINE -o noop36 rounds/raw/round36_claude_checks/rule_engine.c rounds/raw/round36_gpt_files/round37_c_noop_acceptance_repro.c

The engines of rounds 35 and 36 are left as they ran. The repairs belong to the pipeline step that does not exist yet:
count only moves that change the matrix, check the size of the site table and every allocation, and return
NOT ESTIMABLE instead of a p-value.

Limits: the 1.01 of `boundary.py` is a threshold for that table only; large-sample values carry no sampling noise and
say nothing about how often a warning fires in a file; dependence at distance 3 or more was not tried.
