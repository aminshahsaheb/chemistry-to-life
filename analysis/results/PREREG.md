# PREREG: gate 2, Track B (draft v0.2, 2026-12-16)

**Status: DRAFT. Not frozen.** Nothing in this file has been computed on real reads. It becomes binding when a commit whose message starts with `PREREG FROZEN` follows (1) GPT's review of this v0.2 and (2) the maintainer's approval. v0.1 (commit `de6ed46`) is superseded; every change is listed in section 12. Items marked **[OPEN]** are decisions asked of the reviewer.

Written by Claude (round 17) from v0.1 and GPT's round-17 review (`rounds/raw/round17_gpt_review_of_prereg_v01_fa.md`). Ledger references: C-xx in `ledger/claims.yaml`, X-xx in `ledger/corrections.yaml`.

## 1. What this can and cannot show

The seven processed FASTA files carry no per-molecule identifier (C-78), no replicate identifier (each file is its own indexed library, C-79; this does not show that the original reaction had no replicate) and no base qualities (C-81). So **independent molecules cannot be identified, PATH 1 and PATH 3 of the plan cannot be run, and PATH 2 has no family ids** (C-57, C-51). Everything below is a **read-level** analysis. A read-level result describes the data. It cannot be molecule-level evidence.

| output | allowed conclusion |
|---|---|
| 4. descriptive profile | direct report of the data |
| 5. within-triplet pair statistic with frame controls | one of four mechanical labels: "no interpretable excess", "excess with a triplet-frame signature", "excess without a triplet-frame signature", "mixed / undetermined"; named *read-level exploratory statistic* |
| 6. recurrent error-haplotype count | "excess recurrence relative to the conditional independent-site null" (an indirect marker; PCR jackpot, RT, hot spots and chemistry all remain possible) |
| molecule-level conclusion | **not determinable with the current data** |

**Forbidden in any report from this PREREG:** "clustering supported", "clustering confirmed", "clustering beyond heterogeneity", "PCR duplicates detected", "molecule-level evidence", any p-value or interval computed under read independence presented as confirmatory (they may be reported, labelled "anticonservative, read-independence assumed"), and any statement that the toy-model parameters are confirmed or refuted.

## 2. Data

`fidelity_zenodo.zip` (md5 `80e57bd2dc2b5eed17f11abb6bb4c71a`, sha256 `55ef6094a1ec706d34535acd329ef5ddcb9a9ef1adb29b780930efb15eda95ee`), the seven files of `self_analysis_zenodo/processed_self`: QTminusby5TU_NNN, QTminusby5TU_def, QTminusbyQT_NNN, QTminusbyQT_def, QTplusby5TU_def, QTplusby5TU_defhex, QTplusbyQT_defhex (3,778,487 reads, C-74). **Each file is analysed separately. Files are never pooled and never called replicates** (conditions differ). The QT45 files are the focus; the 5TU files go through the same pipeline for comparison. They are not an error-floor control.

References: `QT45plusref`, `QT45minusref`, 74 nt (`TA.CORRECT`). Analysis window = positions `[13:58]` of the span (45 nt), numbered 1 to 45 as in Fig. 4D. **(-) product:** 15 triplets, positions 1 to 45, the frame printed in Fig. 4D (C-77). **(+) product:** 7 triplets (positions 1 to 21), the pre-joined hexamer AUUGAU (positions 22 to 27), 6 triplets (positions 28 to 45). An error at a position = mismatch or deletion of that reference base; insertions are recorded separately and are not position errors (as in the authors' notebook, C-68).

## 3. Read sets and denominators

Denominators kept for every file and every table: **D1** all records; **D2** reads kept by the authors' filter (both primer sites exact substrings, extracted span exactly 74 nt; `TA.authors_filter`); **D3** the reads usable in the set in question.

**Aligner (S0-model and S2).** Global alignment of the extracted span to the 74-nt reference, band 3, unit cost for a mismatch, an insertion and a deletion. **All optimal alignments are enumerated, up to 64.** A read is *usable* if every optimal alignment gives the identical error matrix over the 45 window positions. Otherwise it is **alignment-ambiguous** (also when more than 64 optima exist). No preference for mismatch over gap and no leftmost-gap rule is used (that would choose one alignment arbitrarily, X-38). Ambiguous reads never enter the main matrix; their number and share are reported, and the effect on section 5 is shown by adding them under the leftmost optimal alignment (sensitivity only).

**Analysis sets.**
- **S0-literal:** D2 reads compared position by position with the reference, the authors' definition (C-68). Reported always.
- **S0-model:** D2 reads whose optimal alignments are all gap-free, so the matrix columns are the same molecular positions in every read. **Primary set for section 5.** D2 reads with a gapped or tied-gapped optimum are counted as "internal indel or ambiguous", per file (a read with an insertion and a deletion keeps span 74, so span 74 does not exclude them, C-87).
- **S1, tolerant primers (sensitivity):** each primer site is the unique position at Hamming distance at most 1 (no gaps); if either site has more than one candidate position the read is "primer-ambiguous" and counted, not used; span exactly 74 nt; position-by-position comparison.
- **S2, indel-tolerant (sensitivity):** primer sites exact, span 72 to 76 nt, aligner above.
- **S3, rejected reads (classification only):** D1 minus D2, no model.

**Rejected-read classes**, mutually exclusive, first match in this order: (1) empty record or any character outside ACGT; (2) LEFT or RIGHT occurs more than once (exact); (3) neither LEFT nor RIGHT; (4) LEFT only; (5) RIGHT only; (6) both once, RIGHT before LEFT; (7) both once in order, span not 74 (span histogram); (8) kept. Also the cross-table of the flags and the record-length histogram per class, because only 17.5 % of QTplusbyQT_defhex reads pass (C-74) and the reason is unknown. Where S1 or S2 recover reads, report how many.

## 4. Descriptive profile (no model)

**D1 (all records):** counts, record lengths, primer status only. A positional profile is not made for D1, because the 45 positions are not defined for reads that cannot be located. For D2/S0-literal, S0-model, S1 and S2: read counts and shares; errors at each of the 45 positions; substitution matrix per position; reads with 0, 1, 2, 3 or more errors; per triplet the reads with 0, 1, 2, 3 errors; the hexamer error count separately for (+); insertion and deletion counts and positions (S2); length classes. Tables are written before any statistic is computed.

**Error floor.** The archive has no known-sequence control (the HHz sets are products of another experiment). The floor is **unknown** and nothing is subtracted. How a floor changes a result depends on the statistic. For the statistic of section 5, in my simulations an independent uniform floor lowers the observed ratio R0 (2.98 without a floor, 2.45 at 1 %, 1.67 at 4 %) and leaves the frame contrast unchanged (about 2.1 to 2.2; C-85). That is a simulation under my own generators, not a general result (replaces the v0.1 sentence about "harder to see", X-39).

## 5. Within-triplet conditional pair statistic (the primary read-level statistic)

**Why not `ind_pos` against `clu_pos`.** `ind_pos` has one error rate per triplet (`e = S / (3N)` in `fit_ind_pos`), not one per nucleotide, and `clu_pos` has a triplet probability with one shared split `pi` (C-86). In synthetic data where every error is independent but the three positions of a triplet have different rates, `clu_pos` beat `ind_pos` by DeltaBIC > 10 in 30 % of the replicates of one scenario and in 100 % of those of another; in data with generic proximity dependence that has nothing to do with triplets it won in 100 % (C-84, test `test_old_pair_is_fooled_by_within_triplet_rate_differences`). The pair is therefore **not used**; the code stays only to reproduce C-84. (GPT's requirement: if `clu_pos` wins on independent heterogeneous data, the comparison is unsuitable; it did.)

**Statistic.** Data: the S0-model matrix X (N reads x 45 positions, true = error), one per file. Let q_j be the pooled error rate of position j and w_j = q_j / (1 - q_j). Null: **conditional Bernoulli**, i.e. independent errors with the 45 observed rates, conditioned on each read's own number of errors k_r: P(error set = S given k_r) is proportional to the product of w_j over S. Position-specific rates, including different rates for the three positions of one triplet, and read-to-read differences in the overall error level are both inside this null. T_r = the number of error pairs of read r that lie in the same triplet (sum over triplets of C(c, 2), c = errors of the read in that triplet). The mean and variance of T_r given k_r are **exact** (dynamic programming over blocks, `analysis/within_triplet_test.py`, checked against brute force in `test_conditional_pair_moments_match_brute_force`). R = (observed sum of T_r) / (expected sum). R = 1 means no excess.

**Frames.** R0 uses the true triplets. R1 and R2 use the same construction with the blocks shifted by one and by two positions inside each triplet segment ((-): one segment of 45; (+): the 7-triplet and the 6-triplet segments; the hexamer positions and any position outside a full block are singletons). Triplet-specific dependence raises R0 more than R1 and R2; dependence that depends only on distance raises all three about equally. Contrast: **E = (R0 - 1) / max(max(R1, R2) - 1, 0.05)**. The hexamer of (+) is reported separately as one block of six (15 pairs) with the same code, descriptive only.

**Report per file and per set:** N, reads with at least 2 errors, observed, expected, R0, R1, R2, the null standard error of each R (square root of the exact variance over the expected sum), z (descriptive), E.

**Labels (mechanical, descriptive).** R0 < 1.15: "no interpretable excess". R0 >= 1.15 and E >= 1.6: "excess with a triplet-frame signature". R0 >= 1.15 and E <= 1.15: "excess without a triplet-frame signature (proximity-like or read-level)". Otherwise "mixed / undetermined". A label is robust only if it is the same in S0-model, S0-literal, S1 and S2. **[OPEN-1: thresholds 1.15, 1.6, 1.15; origin below.]** No p-value enters a label.

**Where the thresholds come from** (all synthetic, `python3 -m analysis.triplet_scenarios`, `analysis/triplet_scenarios.py`, tests in `tests/test_numbers.py`; N = 100,000 reads, 20 replicates, medians; C-85):
- independent errors with 45 own rates, including rates that differ inside triplets, with and without a gamma read-level factor: R between 0.917 and 1.015 in all three frames (largest deviation 0.083, strong read heterogeneity). So the bias floor is below 1.10 and 1.15 leaves a margin. z is **not** usable for labels: with read heterogeneity z0 > 2 in 55 % of replicates (constant-in-triplet rates) and z0 < -2 in 70 % and 90 % (wobble rates, gamma 4 and 1.5), while R stays within 0.083 of 1.
- triplet clustering (true alternative, four strengths from R0 about 1.9 to 2.9, also with an independent floor up to 4 %): E between 1.98 and 2.19.
- generic proximity dependence (three strengths): R0 between 1.80 and 3.18, E between 1.00 and 1.01.
- triplet clustering plus proximity on top: E = 1.30 (the "mixed" band).
The margins 1.6 and 1.15 sit between these groups. They were derived from **my own generators**; **[OPEN-4: the second analyst writes an independent generator (other triplet structure, other proximity form, indel-like artefacts) and the margins are re-checked on it before the freeze]**.

**Limits that travel with any result.** (a) z, the null standard errors and everything else here treat reads as independent molecules; with duplicated molecules they are anticonservative. (b) Conditioning on k_r removes some information, because clustered reads also carry more errors in total, so the statistic is conservative in power. (c) Position profiles that differ between high-error and low-error reads make the null slightly off (the residual bias above). (d) The reads passed a Q30 filter on every base (C-81, GPT's direct reading, not reproduced by Claude, D-12), which removes error-prone reads. (e) The reads are RT-PCR products, so synthesis errors cannot be separated from RT, PCR and sequencing errors, and a triplet-specific signature does not say which process made it; a lost or duplicated whole triplet would also look triplet-specific. (f) `het_pos` and `cluhet_pos` are **not implemented** and are not needed by this statistic, because read-level differences in the error count are conditioned away; this has been checked only on gamma read factors. **[OPEN-2: do you also want GPT's marginal-preserving parametric alternative (45 independent rates against a model with one within-triplet dependence parameter) as a second view? It was not implemented here; its read-level heterogeneity behaviour would need the same scenario tests.]**

**No cross-validation, no bootstrap, no ΔBIC.** Random folds over reads would put copies of one sequence in both train and test.

## 6. Recurrent error-haplotype count (indirect marker, descriptive)

Haplotype = the set of (window position, read base) over the errors of a read in S0-model. For each file and each of the groups of reads with exactly 1, exactly 2 and at least 3 errors: the number of distinct haplotypes, the multiplicity distribution, the largest multiplicity, the number of reads in haplotypes of multiplicity at least 2. **Primary number, fixed here: the number of reads in haplotypes of multiplicity at least 2 among reads with at least 3 errors.** The rest is descriptive.

**Null, exact:** each read keeps its observed number of errors; the error positions are drawn from the exact conditional law (weights w_j of section 5; `sample_conditional_bernoulli`, which is exact, whereas successive weighted sampling is not, C-83), and the substituted bases from the observed per-position substitution frequencies; B = 1000, seed 2. The report gives the observed value, the null mean and the 2.5th and 97.5th percentiles. Label: observed above the 97.5th percentile gives "excess recurrence relative to the conditional independent-site null"; otherwise "not above the null". Time measured for sampling alone: 0.28 s per replicate at 500,000 reads (about 5 minutes per file for B = 1000); counting the haplotypes adds time that has not been measured.

This statistic asks about **repeated whole haplotypes**. It is **not** a test of within-triplet dependence (two reads may share a triplet pattern and differ elsewhere); that is section 5. Neither statistic separates PCR from chemistry. One primary statistic per file and no confirmatory p-values means no multiple-testing correction is applied; the table is descriptive. **[OPEN-3: is the 97.5th percentile of B = 1000 draws an acceptable descriptive cut, and is it enough that the null keeps each read's error count but not the dependence of the position profile on that count?]**

## 7. Unique-haplotype sensitivity (descriptive only)

Recompute R0, R1, R2 of section 5 on collapsed sets: (A) every haplotype with at least 3 errors counted once; (B) every haplotype with at least 1 error counted once; error-free reads keep their observed count. **Report only the ratios.** No z, no p-value, no BIC and no null standard error, because after collapsing the exact null law no longer applies. A large difference between R0 of the collapsed and the read-weighted set means a few frequent haplotypes drive the result. This does not replace independent molecules.

## 8. Order of work and who verifies

1. Before the freeze, the second analyst writes the independent generator (OPEN-4); the pipeline scripts `analysis/track_b_*.py` (aligner with all-optima enumeration, set builders, rejected-read classes, recurrence statistics) are written and tested on synthetic data and listed here by name and commit. Already in place and tested: `analysis/within_triplet_test.py`, `analysis/triplet_scenarios.py`. 2. Freeze (`PREREG FROZEN`). 3. Run on the maintainer's machine, `python3 -I`, zip read in place, nothing extracted or executed. Measured at 500,000 synthetic reads: the three-frame scan takes 0.3 s. 4. Tables first (section 4), then sections 5 to 7; every output file carries the commit hash, the zip sha256, B and the seeds. 5. `RESULTS.md` states what was done, what was not done and the label of each output. 6. The other analyst, or an agent that did not write the code, reproduces the headline numbers before they enter the ledger. A positive result that fails a criterion here is not reported as positive.

## 9. Robustness checks (labelled, never the headline)

The frames R1 and R2 are part of section 5, not an extra. Further: the hexamer treated as two triplets; the labels at the margins 1.10 / 1.20 and 1.4 / 1.8; sets S0-literal, S1, S2 against S0-model; the byQT and by5TU files compared descriptively; recurrence null with B = 1000 and a second seed.

## 10. What is not done and why

No raw-FASTQ analysis (about 20 GB, Dryad login). The three bases removed before the FASTA files cannot identify molecules (64 values). The raw FASTQ could still be needed to see the effect of the Q30 filter; that is a **separate decision**, to be taken after Track B, not part of this PREREG. No molecule-level or replicate analysis. No toy-model parameter claim.

## 11. Known unknowns

Supplementary Methods not opened by either analyst (library preparation, kit use, UMI; C-79, C-81). The Dryad README statements (R1 only for the self data, the first three bases removed, Q30 on every base, Cutadapt demultiplexing) are GPT's direct reading, repeated in round 17, and are not reproduced by Claude (C-88, D-12). Which file corresponds to which paper number beyond the two tested in Track A (C-70). Why 82.5 % of QTplusbyQT_defhex reads fail the filter (section 3 is meant to answer it). The seventh nucleotide after the 3' index (C-78). How closely real data resemble my synthetic scenarios.

## 12. Amendments

| section | v0.1 text (commit `de6ed46`) | v0.2 text | reason |
|---|---|---|---|
| 1 | "no replicates" | no replicate identifier in the processed data | GPT round 17, row 1 |
| 1, 5 | primary model comparison `ind_pos` against `clu_pos`, ΔBIC labels, bootstrap | conditional within-triplet pair statistic with frame controls, ratio labels, no ΔBIC | `ind_pos` has one rate per triplet and the pair is fooled by rate differences inside triplets (C-84, C-86; GPT round 17, section 4) |
| 3 | S0 position by position; S2 ties: prefer mismatch, then leftmost gap | S0-literal and S0-model; S2 and S0-model use all optimal alignments, ambiguous reads reported and excluded | span 74 does not prove no internal indel (C-87); tie rules choose arbitrarily (X-38) |
| 3 | S1: one mismatch allowed per primer | Hamming distance at most 1, no gaps, multiple candidate sites make the read ambiguous | GPT round 17, row 3 |
| 3 | rejected classes: no site, LEFT only, RIGHT only, wrong order, repeated site, span | empty/non-ACGT first, repeated sites before LEFT-only and RIGHT-only | GPT round 17, question 4 |
| 4 | positional profile for D1 | D1 only counts, lengths, primer status | GPT round 17, row 4 |
| 4 | "a uniform floor would make clustering harder to see" | direction is statistic-specific; simulation result for section 5 stated with its limits | X-39 |
| 6 | haplotype null by weighted sampling without replacement; recurrence as the clustering test | exact conditional sampler; recurrence separated from the within-triplet statistic; one primary number; no confirmatory p-values | C-83; GPT round 17, question 3 |
| 7 | refit ΔBIC and m on capped data | ratios only | GPT round 17, row 7 |
| 8 | synthetic-data scripts before the freeze | adds the independent generator (OPEN-4) and the synthetic validation of section 5 | GPT round 17, row 8 |
| 10 | raw FASTQ discussed only for molecule identity | separate decision about Q30 sensitivity | GPT round 17, row 10 |
| 11 | Dryad statements "open" | stated as GPT's direct reading, repeated, not reproduced by Claude | C-88 |
