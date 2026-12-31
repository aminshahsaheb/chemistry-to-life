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
| `extra_rules.py` | added after the above: what asking for the direction in both sets costs; hidden read classes under the conditional test |
| `adjacent.py` | added after a look at the whole path: does the frame contrast answer to errors that are merely next to each other, and does a correction remove that? |

Predictions, so that the runs can fail them:

1. His rule rejects at most about 5%/7 of the null data sets (with 199 draws the exact level is 1/200).
2. With many reads whose whole hexamer is damaged, redrawing all 45 columns rejects more than 5%; holding the hexamer,
   which conditions on each read's hexamer, does not.
3. The test on identical reads rejects about 5% of null data sets and nearly all with many copies, and
   1 + 2 * excess identical pairs / reads estimates E[c^2]/E[c] of the copy numbers c (1.1, 2.5 and 5.8 here).
4. At the real sizes a share far below 2% of reads with a planted pair is detected.

## Predictions of the later runs

Those of `extra_rules.py` and `adjacent.py` are in their docstrings and were committed before the first run of each.

## Seen before this commit

The compiled statistic against `frame_scan()` on 80 matrices; one to seven data sets of each scenario, to time the
runs and to try the summary (their rejection rates and design effects were visible); the GPT checks on 200 rows per
rate and on 15 cases. That trial showed that the compiled selection rule of round 35 lacks the condition of the S0
sets that no primer site occurs twice; `rule_engine.c` adds it, and `gpt_checks.py selection` counts the difference.

## Results

| question | result | file |
|---|---|---|
| his statistic and selection against the repository | largest difference 8.9e-16 on 300 matrices; 0 different rows in 24,000 | `gpt_statistic.txt`, `gpt_selection.txt` |
| his kernel on listable cases | symmetric and closed; not connected in 2 of 600 | `gpt_kernel.txt` |
| his program against the compiled engine | agreement except the p of one file, which comes from the sign condition | `gpt_crossrun.txt`, `gate_case.txt` |
| level of the three forms of the rule | 0.50 to 0.57% at 5%/7; Holm families 3.4 to 3.9% | `rule_study.txt` |
| level and power of the proposed definition | like his rule; Holm families 3.0 and 3.7% | `proposed_rule.txt` |
| cost of asking for both sets | 0.4 to 1.4 points at 5%, none at 5%/7 | `extra_rules.txt` |
| hidden read classes, independent inside each | rejected at 5%/7 in 100 to 5% of data sets, by arrangement and contrast | `extra_rules.txt` |
| null centre of C at the sizes of the files | up to 11.8 null SD from 0 (19.1 with a wider spread and read quality) | `real_centre.txt`, `real_gate.txt` |
| smallest detectable planted share at those sizes | about 0.15 to 0.29% of reads | `real_effect.txt` |
| errors merely next to each other | move C' in the direction of the claim for 34 to 36% of position profiles | `adjacent_exact.txt`, `adjacent_check.txt` |
| two repairs for that | neither works | `adjacent_exact.txt` (column M), `adjacent_repair.txt` |

## Predictions against results

| prediction | outcome |
|---|---|
| 1. his rule rejects at most about 5%/7 of null data sets | held (0.50 and 0.53%) |
| 2. redrawing the hexamer of damaged reads rejects more than 5%, holding it does not | held (10 to 12% against 5.1%) |
| 3. the identical-read test rejects about 5% of null sets and nearly all with many copies | the first part failed: 0.03 to 0.69%; the second held and the design effect comes out 1.09, 2.48, 5.76; it also rejects 95% of damaged-hexamer sets |
| 4. a share far below 2% is detected at the real sizes | held |
| `extra_rules` 1: both sets cost less than one point | failed narrowly at a planted share of 2% (1.4 points at 5%) |
| `extra_rules` 2: strong alternating and random classes are nearly always rejected | held |
| `adjacent` 1: close errors move C' in the direction of the claim for some profiles | held |
| `adjacent` 2: M is closer to 0 than C' | held in the median, failed in the tails |
| `adjacent` 3: the correction leaves fewer than 10% in the direction of the claim for unknown mechanisms | failed: 12 to 36% |
| `adjacent` 4: a planted signal survives the correction | held (all of it alone; median 0.90 with close errors added) |

## Deviations and limits

- The first run of the power question (share 0.1%) was stopped because the estimate meant nothing
  (`real_effect_f001_stopped.txt`); the second share was chosen after seeing that.
- Restarts of the working machine interrupted `extra_rules.py` and `real_sizes.py`; both were made resumable (only
  input and output changed).
- `adjacent.py repair` was first set to 300 profiles per row, passed a 10 minute limit after one row and was run with 100.
- The position profiles of all runs are assumed (lognormal), not measured. Rates at the real sizes are taken from the
  Track A share of error-free reads as if all positions were alike.
- Seconds per draw in `real_effect.txt` were measured beside another run and are not for costing.

## Build

```bash
gcc -O3 -mpopcnt -shared -fPIC -o W/rule.so rule_engine.c          # W: an empty working folder
python3 -I gpt_checks.py REPO W selection                          # REPO: the repository root
python3 -I gpt_checks.py REPO W statistic
python3 -I gpt_checks.py REPO W kernel
python3 -I gpt_crossrun.py REPO W W/cross                          # his program, about 10 minutes on 2 cores
python3 -I rule_study.py REPO W W/rule_study.jsonl                 # resumable; --budget SECONDS; about 3 h on 2 cores
python3 -I rule_study.py --summary rule_study.jsonl.gz
python3 -I proposed_rule.py REPO W W/proposed.jsonl                # resumable
python3 -I proposed_rule.py --summary proposed.jsonl.gz rule_study.jsonl.gz
python3 -I extra_rules.py REPO W W/extra.jsonl
python3 -I extra_rules.py --summary extra.jsonl.gz proposed.jsonl.gz
python3 -I real_sizes.py REPO W centre
python3 -I real_sizes.py REPO W effect 0.005 2                     # seconds per draw mean something only if run alone
python3 -I gate_case.py REPO W
python3 -I adjacent.py REPO exact                                  # no sampling; several minutes
python3 -I adjacent.py REPO check W
python3 -I adjacent.py REPO repair                                 # about 10 to 20 minutes
```

Seeds are hashes of fixed strings.
