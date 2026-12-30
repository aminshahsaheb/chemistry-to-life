# Round 36: checks of GPT's answer to round 35

Texts checked: [`round35_gpt_reply_fa.md`](../round35_gpt_reply_fa.md) (GPT calls it round 36) and his program in
[`round35_gpt_files/`](../round35_gpt_files/), both unedited.

**Status.** Synthetic reads only. Diagnostics for the second analyst to review, not registered runs; nothing here
chooses a design. No per-read statistic was computed on a real read.

## Plan, written before the runs

| file | question |
|---|---|
| `gpt_checks.py selection` | does his selection rule agree with `classify()`, including compensating shifts and a second primer site? |
| `gpt_checks.py statistic` | do his R0, R1, R2 and C agree with `frame_scan()`? |
| `gpt_checks.py kernel` | on listable cases: is his transition matrix symmetric, closed and connected, and does the compiled chain visit the same set? |
| `gpt_crossrun.py` | his whole program against the compiled engine on seven synthetic files made after it arrived |
| `rule_study.py` | per-file size at 5% and 5%/7, Holm over 1,000 families, three forms of the decision rule, the hexamer, copies of molecules, a test on identical reads, three chain lengths |
| `real_sizes.py centre` | at the sizes of the seven files, where does the null put C? |
| `real_sizes.py effect` | at those sizes, how small a planted share is detected, and what does the run cost? |
| `real_sizes.py gate` | added after `centre`: with a null centre far from 0, what does each rule report for a planted signal? |
| `gate_case.py` | added after the cross-run: why the two implementations gave p 0.38 and 1.00 for one file |
| `proposed_rule.py` | added after the above: size and power of the definition Claude proposes, on data sets of `rule_study.py` |

Predictions, so that the runs can fail them:

1. His rule rejects at most about 5%/7 of the null data sets (with 199 draws the exact level is 1/200).
2. With many reads whose whole hexamer is damaged, redrawing all 45 columns rejects more than 5%; holding the hexamer,
   which conditions on each read's hexamer, does not.
3. The test on identical reads rejects about 5% of null data sets and nearly all with many copies, and
   1 + 2 * excess identical pairs / reads estimates E[c^2]/E[c] of the copy numbers c (1.1, 2.5 and 5.8 here).
4. At the real sizes a share far below 2% of reads with a planted pair is detected.

## Seen before this commit

The compiled statistic against `frame_scan()` on 80 matrices; one to seven data sets of each scenario, to time the
runs and to try the summary (their rejection rates and design effects were visible); the GPT checks on 200 rows per
rate and on 15 cases. That trial showed that the compiled selection rule of round 35 lacks the condition of the S0
sets that no primer site occurs twice; `rule_engine.c` adds it, and `gpt_checks.py selection` counts the difference.

## Build

```bash
gcc -O3 -mpopcnt -shared -fPIC -o W/rule.so rule_engine.c          # W: an empty working folder
python3 -I gpt_checks.py REPO W selection                          # REPO: the repository root
python3 -I gpt_checks.py REPO W statistic
python3 -I gpt_checks.py REPO W kernel
python3 -I gpt_crossrun.py REPO W W/cross                          # his program, about 10 minutes on 2 cores
python3 -I rule_study.py REPO W rule_study.jsonl                   # resumable; --budget SECONDS; about 1.5 h on 2 cores
python3 -I rule_study.py --summary rule_study.jsonl
python3 -I real_sizes.py REPO W centre
python3 -I real_sizes.py REPO W effect                             # run alone: it reports seconds per draw
```

Seeds are hashes of fixed strings.
