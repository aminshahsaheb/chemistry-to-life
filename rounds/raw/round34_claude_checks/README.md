# Round 34: checks of GPT's answer to round 33 and of its correction

Texts checked: [`round33_gpt_reply_fa.md`](../round33_gpt_reply_fa.md) and
[`round33_gpt_correction_fa.md`](../round33_gpt_correction_fa.md), both unedited. The correction replaces
sections 2 and 4 of the reply. GPT wrote that he ran nothing and changed nothing in the repository.

**Status of these checks.** Synthetic reads, written after GPT's definitions had been received; diagnostics, not
registered runs. The only figures from real data are the seven perfect shares of
[`TRACK_A_RESULT_run1.md`](../../../analysis/results/TRACK_A_RESULT_run1.md), which were already recorded. No
per-read statistic was computed on a real read.

## Files

| file | question | answer in one line |
|---|---|---|
| `null_through_selection.py`, `.jsonl`, `summarize.py`, `summarize.txt`, `selection_check.txt` | with substitutions only, and the reads passed through both rules, are R0 and Z_C centred in each set? | R0 of S0-model is 0.66 to 0.75 on average and above 1 in 0 of 78 data sets; its Z_C is shifted upwards on (-) at rates 0.02 and 0.05, more at 400,000 reads than at 50,000 |
| `planted_signal.py`, `planted_signal.txt`, `planted_signal_z.txt` | what does the condition R0 > 1 do to a real triplet-aligned excess? | at rate 0.05 with a planted pair in 0.5 to 2 % of reads, S0-anchor meets R0 > 1 and C > 0 in every data set and S0-model in none |
| `grid_and_cost.py`, `grid_and_cost.txt` | do the calibration rates cover the files, and what does the corrected design cost? | six of seven files lie above 0.02; about 1,600 core-hours for the inner draws, not 500; about 50 to 60 without them |

## Run again

From this folder, with `REPO` the root of the repository and `W` an empty working folder:

```bash
gcc -O3 -shared -fPIC -o W/edit_cost.so ../round33_claude_checks/edit_cost.c
python3 -I null_through_selection.py REPO W/edit_cost.so W/check.jsonl --check
python3 -I null_through_selection.py REPO W/edit_cost.so W/null.jsonl            # resumable; --budget SECONDS
python3 -I summarize.py null_through_selection.jsonl
python3 -I planted_signal.py REPO W/edit_cost.so
python3 -I planted_signal.py REPO W/edit_cost.so --z
python3 -I grid_and_cost.py REPO W/edit_cost.so
```

The fast selection used here keeps and rejects the same reads as `classify()` of
`analysis/track_b_02_sets.py` in 36,000 memberships (`selection_check.txt`). The timing lines of
`grid_and_cost.txt` depend on the machine and its load; the cost of the inner draws is computed from the per-draw
times of [`feasibility.txt`](../round33_claude_checks/feasibility.txt).

## Limits

- Three to ten data sets per cell; the sizes of the shifts are estimates, their signs repeat.
- Error rates uniform over positions and independent between reads; no uneven profile and no heterogeneity.
- The primer sites are never changed here. A read with a changed primer site leaves D2 before either rule, so this
  changes N and not the window.
- The planted signal is one shape: two positions of one triplet block.
- All times are for the present Python statistic with a compiled alignment routine; a fully compiled version
  would be faster by a factor that has not been measured.
