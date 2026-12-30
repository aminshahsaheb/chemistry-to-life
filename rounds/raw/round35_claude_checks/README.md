# Round 35: checks of GPT's answer to round 34, and a second null

Texts checked: [`round34_gpt_reply_fa.md`](../round34_gpt_reply_fa.md) (GPT calls it the draft of round 35) and his
program in [`round34_gpt_files/`](../round34_gpt_files/), both unedited.

**Status of these checks.** Synthetic reads only, written after GPT's points had been received. They are
diagnostics, not registered runs, and nothing here chooses a design: that needs the second analyst's review. No
per-read statistic was computed on a real read.

## Files

| file | question | answer in one line |
|---|---|---|
| `blind_r012.py`, `.txt`, `blind_r012_mutant.txt` | does GPT's program for R0, R1, R2 and C agree with the repository on data made after it arrived? | 24 groups, 219,802 reads: none different (largest difference 4.9e-11); a changed frame convention differs in 21 |
| `pass_rates.py`, `.txt` | how often does a correct method pass the acceptance rule? | 12 cells: 0.855 with the threshold known exactly, 0.48 with 1,000 training families per cell |
| `conditional_engine.c`, `conditional_test.py`, `conditional_check.txt` | a null given the margins of the selected reads, and the checks of its parts | selection as `classify()`, C as `frame_scan`, margins kept, uniform on a case with 8 matrices |
| `conditional_results.jsonl`, `conditional_summary.py`, `.txt` | size and power against the plug-in null, 3,500 data sets | both near 5 % on independent errors; same power; both about 13 % when molecules are read more than once |
| `conditional_joint.py`, `.jsonl`, `conditional_joint.txt` | one chain for both primary sets, so that the maximum over them is calibrated | maximum of the two sets rejects 6.0 and 5.7 % on independent errors (both intervals hold 5 %); 28.5 and 64 % with planted pairs in 1 and 2 % of reads |
| `conditional_hexamer.py`, `.jsonl`, `conditional_hexamer.txt` | on the (+) strand, do clustered errors inside the hexamer unit mislead the test, and should its columns be held? | 4.3 to 6.0 % rejected at a nominal 5 % in both variants: not misled in the two cases tried |
| `conditional_cost.py`, `.txt` | time at the real sizes, and cost of the nested plug-in validation | 7 core-hours for 14 statistics and 999 draws; about 1,200 to 9,000 core-hours per validation cell |

## The conditional test in one paragraph

Null hypothesis: substitutions are independent between positions, with odds p/(1-p) that may differ between
positions and letters and be multiplied by a factor belonging to each read. Under it, given the number of substitutions of every selected read
and the count of every (position, letter), all matrices with these margins whose reads pass the rule are equally
likely. A chain that exchanges substitutions between reads, refusing moves that break the rule, samples them; with
the parallel construction of Besag and Clifford (1989) the p-value is valid for any chain length, so the length
affects power only. No rate is estimated, and primer-site and hexamer rates are not needed. The statistic is the one
of section 5 of the PREREG, whose expected value already conditions on the number of errors of each read. Exact
tests of this kind for binary matrices are known (Ponocny 2001, for the Rasch model).

## Run again

From this folder, with `REPO` the root of the repository and `W` an empty working folder:

```bash
python3 -I blind_r012.py REPO ../round34_gpt_files/round35_independent_r012.py W          # --mutant for the control
python3 -I pass_rates.py
gcc -O3 -mpopcnt -shared -fPIC -o W/engine.so conditional_engine.c
gcc -O3 -shared -fPIC -o W/edit_cost.so ../round33_claude_checks/edit_cost.c
python3 -I conditional_test.py REPO W --check
python3 -I conditional_test.py REPO W --run W/results.jsonl            # resumable; --budget SECONDS; about 1 h on 2 cores
python3 -I conditional_summary.py conditional_results.jsonl
python3 -I conditional_joint.py REPO W W/joint.jsonl                   # resumable
python3 -I conditional_hexamer.py REPO W W/hexamer.jsonl            # resumable
python3 -I conditional_cost.py REPO W
```

Seeds are hashes of fixed strings, so the data sets are the same on every run with the same numpy version.

## Limits

- One mean rate (0.04), one uneven profile law, one size (3,000 reads) for the size and power runs; one shape of
  planted signal; one law of copies per molecule.
- The first size and power runs use S0-model alone; the joint runs use both sets of one file. The maximum over 7
  files is not simulated; its calibration rests on exchangeability.
- Mixing at the real sizes has not been measured. It affects power, not validity.
- The argument for validity assumes independent reads. Copies of one molecule break it (`duplicates`).
- Contamination by another template and compensating pairs that pass the rule are dependence for this test, as for
  any null of independent substitutions. A rejection does not say what caused it.
- Four data sets (uneven 0 and 1, read-quality 1, planted-2 0) were run while the code was being timed and their
  outputs seen before the scenario list was committed. The chain length was then cut from 5 to 2 moves per
  substitution and the numbers of data sets were lowered, before the commit.
