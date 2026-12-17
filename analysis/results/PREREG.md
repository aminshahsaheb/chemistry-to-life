# PREREG: gate 2, Track B (draft v0.4, 2026-12-17)

**Status: DRAFT. Not frozen.** Nothing in this file has been computed on real reads. It becomes binding when a commit whose message starts with `PREREG FROZEN` follows (1) GPT's review of this v0.4 and (2) the maintainer's approval. v0.1 (commit `de6ed46`), v0.2 (commit `0cc3784`) and v0.3 (commit `9ce33ab`) are superseded; every change is listed in section 12. Items marked **[OPEN]** are decisions asked of the reviewer. **In v0.4 the mechanical pattern labels are inactive: section 5 reports numbers, not labels, until the calibration listed in section 8 is done.**

Written by Claude (round 19) from v0.3, GPT's round-19 review (`rounds/raw/round19_gpt_reply_fa.md`: the parity scenario, false structure labels for independent errors at rate 0.005, zeros dropped from D, the plus geometry) and the Supplementary Materials (`analysis/results/SUPPLEMENT_NOTES.md`). Earlier: v0.3 came from GPT's round-18 reply (hidden read classes, C-89), v0.2 from GPT's round-17 review. Ledger references: C-xx in `ledger/claims.yaml`, X-xx in `ledger/corrections.yaml`.

## 1. What this can and cannot show

The seven processed FASTA files carry no per-molecule identifier (C-78), no replicate identifier (each file is its own indexed library, C-79; this does not show that the original reaction had no replicate) and no base qualities (C-81). So **independent molecules cannot be identified, PATH 1 and PATH 3 of the plan cannot be run, and PATH 2 has no family ids** (C-57, C-51). Everything below is a **read-level** analysis. A read-level result describes the data. It cannot be molecule-level evidence.

| output | allowed conclusion |
|---|---|
| 4. descriptive profile | direct report of the data |
| 5. within-triplet co-occurrence statistic with frame and cross-block controls | the numbers R0, R1, R2, E (or NOT ESTIMABLE), D with its null, G, named *read-level exploratory statistic*. **No mechanical label in v0.4.** A reading of the numbers names a pattern in the data; it never says dependence, clustering or a mechanism |
| 6. recurrent error-haplotype count | "excess recurrence relative to the specified pooled-site conditional null" (an indirect marker; PCR jackpot, RT, hot spots, chemistry and read classes with different position profiles all remain possible) |
| molecule-level conclusion | **not determinable with the current data** |

**Forbidden in any report from this PREREG:** "clustering supported", "clustering confirmed", "clustering beyond heterogeneity", "direct dependence", "triplet-frame signature" used as evidence of a mechanism, "PCR duplicates detected", "molecule-level evidence", any p-value or interval computed under read independence presented as confirmatory (they may be reported, labelled "anticonservative, read-independence assumed"), and any statement that the toy-model parameters are confirmed or refuted.

## 2. Data

`fidelity_zenodo.zip` (md5 `80e57bd2dc2b5eed17f11abb6bb4c71a`, sha256 `55ef6094a1ec706d34535acd329ef5ddcb9a9ef1adb29b780930efb15eda95ee`), the seven files of `self_analysis_zenodo/processed_self`: QTminusby5TU_NNN, QTminusby5TU_def, QTminusbyQT_NNN, QTminusbyQT_def, QTplusby5TU_def, QTplusby5TU_defhex, QTplusbyQT_defhex (3,778,487 reads, C-74). **Each file is analysed separately. Files are never pooled and never called replicates** (conditions differ). The QT45 files are the focus; the 5TU files go through the same pipeline for comparison. They are not an error-floor control.

References: `QT45plusref`, `QT45minusref`, 74 nt (`TA.CORRECT`). Analysis window = positions `[13:58]` of the span (45 nt), numbered 1 to 45 as in Fig. 4D. **(-) product:** 15 triplets, positions 1 to 45, the frame printed in Fig. 4D (C-77). **(+) product:** 7 triplets (positions 1 to 21), the pre-joined hexamer AUUGAU (positions 22 to 27), 6 triplets (positions 28 to 45). An error at a position = mismatch or deletion of that reference base; insertions are recorded separately and are not position errors (as in the authors' notebook, C-68).

## 3. Read sets and denominators

Denominators kept for every file and every table: **D1** all records; **D2** reads kept by the authors' filter (both primer sites exact substrings, extracted span exactly 74 nt; `TA.authors_filter`); **D3** the reads usable in the set in question.

**Aligner (S0-model and S2).** Global alignment of the extracted span to the 74-nt reference, band 3, unit cost for a mismatch, an insertion and a deletion. **All optimal alignments are enumerated, up to 64.** A read is *usable* if every optimal alignment gives the identical error matrix over the 45 window positions.

**Band (exact, replaces "band 3", GPT round 18).** The band is enlarged until no path outside it can be as cheap as the best path inside it: a path that reaches offset s from the main diagonal costs at least 2s minus the length difference of span and reference, so when the best in-band cost c satisfies 2(b + 1) - d > c, with d = abs(span length - reference length) (unit costs; GPT round 19 derived the same bound), the in-band optimum is the unbanded optimum. The result is the unbanded set of optimal alignments, at the price of a wider band for reads with many differences.

**Repeated primer sites inside D2 (GPT round 18, C-92).** The authors' filter takes the first occurrence of each primer (`seq.index`), so a read in D2 can contain LEFT or RIGHT more than once. Such reads are flagged inside D2 ("D2-repeat"), counted per file, and kept out of S0-model, S1 and S2. The same check applies to **every** read considered for S1 and S2, including reads with a span of 72 to 76 nt that are not in D2: a read in which LEFT or RIGHT occurs more than once is excluded and counted as primer-ambiguous (GPT round 19). S0-direct is reported **twice**, with and without the D2-repeat reads. Otherwise it is **alignment-ambiguous** (also when more than 64 optima exist). No preference for mismatch over gap and no leftmost-gap rule is used (that would choose one alignment arbitrarily, X-38). Ambiguous reads never enter the main matrix; their number and share are reported, and the effect on section 5 is shown by adding them under the leftmost optimal alignment (sensitivity only).

**Analysis sets.**
- **S0-direct:** D2 reads compared position by position with the reference. This is **not** the authors' positional method: they align with BBMap (minid 0.6) and count with `samtools mpileup` and a variant counter (C-71, C-73). Track A reproduced only their filter and their perfect-read fraction; their positional fidelity is not reproduced here (X-41). Reported always, in two versions: with and without the D2-repeat reads.
- **S0-model:** D2 reads without a repeated primer site (below) whose optimal alignments are all gap-free, so the matrix columns are the same molecular positions in every read. **Primary set for section 5.** D2 reads with a gapped or tied-gapped optimum are counted as "internal indel or ambiguous", per file (a read with an insertion and a deletion keeps span 74, so span 74 does not exclude them, C-87).
- **S1, tolerant primers (sensitivity):** each primer site is the unique position at Hamming distance at most 1 (no gaps); if either site has more than one candidate position the read is "primer-ambiguous" and counted, not used; span exactly 74 nt; position-by-position comparison.
- **S2, indel-tolerant (sensitivity):** primer sites exact and each occurring exactly once in the read (see above), span 72 to 76 nt, aligner above.
- **S3, rejected reads (classification only):** D1 minus D2, no model.

**Rejected-read classes**, mutually exclusive, first match in this order: (1) empty record or any character outside ACGT; (2) LEFT or RIGHT occurs more than once (exact; for D2 reads this is the D2-repeat flag above); (3) neither LEFT nor RIGHT; (4) LEFT only; (5) RIGHT only; (6) both once, RIGHT before LEFT; (7) both once in order, span not 74 (span histogram); (8) kept. Also the cross-table of the flags and the record-length histogram per class, because only 17.5 % of QTplusbyQT_defhex reads pass (C-74) and the reason is unknown. Where S1 or S2 recover reads, report how many.

## 4. Descriptive profile (no model)

**D1 (all records):** counts, record lengths, primer status only. A positional profile is not made for D1, because the 45 positions are not defined for reads that cannot be located. For D2/S0-direct, S0-model, S1 and S2: read counts and shares; errors at each of the 45 positions; substitution matrix per position; reads with 0, 1, 2, 3 or more errors; per triplet the reads with 0, 1, 2, 3 errors; the hexamer error count separately for (+); insertion and deletion counts and positions (S2); length classes. Tables are written before any statistic is computed.

**Error floor.** The archive has no known-sequence control (the HHz sets are products of another experiment). The floor is **unknown** and nothing is subtracted. How a floor changes a result depends on the statistic. For the statistic of section 5, in my simulations an independent uniform floor lowers the observed ratio R0 (2.98 without a floor, 2.45 at 1 %, 1.67 at 4 %) and leaves the frame contrast unchanged (about 2.1 to 2.2; C-85). That is a simulation under my own generators, not a general result (replaces the v0.1 sentence about "harder to see", X-39).

## 5. Within-triplet co-occurrence statistic with frame and cross-block controls (the primary read-level statistic)

**Why not `ind_pos` against `clu_pos`.** `ind_pos` has one error rate per triplet (`e = S / (3N)`), not one per nucleotide (C-86); in synthetic data with independent errors but different rates inside triplets `clu_pos` won by DeltaBIC > 10 in 30 % to 100 % of replicates, and it also won for proximity dependence with no triplet structure (C-84). The pair is not used; the code stays only to reproduce C-84.

**What this statistic can and cannot show (identifiability).** From pooled reads, two different things look alike: (i) errors that co-occur inside a triplet because of a triplet-level event in the molecule or its copying, and (ii) a mixture of read classes whose position profiles differ (GPT's scenario, C-89). A mixture of classes whose "hot" triplets are exchangeable across triplets **is** (i), by construction, and cannot be told apart. The cross-block spread D below sees only heterogeneity in the pairwise cross-block ratios. It does not detect every hidden class or every non-exchangeable pattern: hidden structure whose pairwise margins and ratios are balanced is invisible to it (GPT's parity scenario, C-99, X-42). So the strongest allowed output is a **pattern**, not dependence and not a mechanism.

**Within-triplet statistic.** Data: the S0-model matrix X (N reads x 45 positions, true = error), one per file. q_j = pooled error rate of position j, w_j = q_j / (1 - q_j). Null: independent errors with the 45 observed rates **conditioned on each read's own number of errors k_r** (conditional Bernoulli: P(error set S given k_r) proportional to the product of w_j over S). T_r = number of error pairs of read r inside the same triplet. Mean and variance of T_r given k_r are exact (`analysis/within_triplet_test.py`, `test_conditional_pair_moments_match_brute_force`). R0 = observed / expected. Frames: R1 and R2 use blocks shifted by one and two positions inside each triplet segment ((-): one segment of 45; (+): the 7-triplet and the 6-triplet segments; hexamer positions and positions outside full blocks are singletons). The hexamer of (+) is a separate block of six, descriptive only. **E = (R0 - 1) / (max(R1, R2) - 1), reported only if max(R1, R2) - 1 >= 0.05; otherwise E is NOT ESTIMABLE** (the 0.05 floor of v0.2 turned two controls below 1 into E = 17 in GPT's scenario, X-40).

**Cross-block diagnostic.** For every pair of different triplets (a, b): O_ab = observed pairs with one error in a and one in b; E_ab = their exact expectation under the same conditional null (exact pair-inclusion probabilities w_i w_j e_(k-2) / e_k, checked against brute force by both analysts, C-104); the pairs are those of the geometry: **(-): 15 triplets, 105 pairs; (+): the 7 + 6 triplets, 78 pairs, the hexamer positions are reported separately and are singletons in the frame scan** (`W.MINUS_BLOCKS`, `W.PLUS_BLOCKS`, `W.PLUS_SEGMENTS`). **D = standard deviation of log((O_ab + 0.5) / (E_ab + 0.5)) over all pairs with E_ab > 0** (the v0.3 statistic dropped the pairs with O_ab = 0; it stays only as D_drop0 to reproduce C-90; C-101). The pseudocount 0.5 is a registered choice; 0.1 and 1 are in the robustness list. **G = D / (R0 - 1)** is reported only when R0 > 1 and **is never used for a decision**. Triplet-aligned dependence whose hot triplets are independent across triplets leaves the cross ratios alike (small D); read classes with different position profiles make them differ.

**D against its own null (new in v0.4).** D depends on the error rate and on N, because sparse pair counts make O/E vary (C-100). So D is always reported with B exact conditional draws of the same data (each read keeps its number of errors; `cross_structure`): null mean, standard deviation, 97.5th percentile, ratio D / null mean, and the number of draws at or above D. **B >= 1000 for every reported number** (about 1 minute at 50,000 reads and 10 minutes at 500,000 reads per file and set, C-105); 100 in the simulations below. This is descriptive: no p-value is used for a conclusion. Whether a margin on the ratio can separate hidden classes from triplet-aligned dependence is not decided (see the table and **[OPEN-1]**).

**Report per file and per set:** N, reads with at least 2 errors, observed, expected, R0, R1, R2, null standard error of each R (descriptive), E (or NOT ESTIMABLE: only when max(R1, R2) - 1 >= 0.05), D, the number of pairs, of pairs with O = 0 and of pairs with E = 0, the null of D as above, and G. **No label.** The seven labels of v0.3 (R0 < 1.15 no interpretable excess; E < 0.85 shifted frame; G >= 0.5 cross-block structure; E not estimable; G <= 0.2 and E >= 1.6 triplet-frame pattern; G <= 0.2 and E <= 1.15 co-occurrence without a registered-frame contrast; otherwise mixed) stay in `W.pattern_label` as a **proposal with `W.LABELS_ACTIVE = False`**; they are not used until the calibration of section 8 is done. If they return, "proximity-like" becomes "co-occurrence without a strong registered-frame contrast" and "cross-block structure" stays a description of the observed ratios, not an inference about read classes (GPT round 19). Results are compared across S0-model, S0-direct, S1 and S2. No p-value enters any statement (z is biased by read heterogeneity: C-85).

**Synthetic validation of the v0.3 proposal (labels inactive in v0.4)** (`python3 -m analysis.triplet_scenarios --N 50000 --K 10 --no-old-pair`, medians of 10 replicates; every replicate gave the label shown; C-85, C-89, C-90):

| scenario | R0 / R1 / R2 | D | G | label |
|---|---|---|---|---|
| independent errors, rates constant or different inside triplets (1, 2) | 1.00 / 1.00 / 1.00 to 1.01 | 0.018 to 0.027 | | no interpretable excess |
| independent + read heterogeneity, gamma 4 (3, 4) | 1.01 / 1.01 / 1.01 and 0.98 / 0.98 / 0.96 | 0.031, 0.047 | | no interpretable excess |
| independent + strong read heterogeneity, gamma 1.5 (5) | 0.96 / 0.95 / 0.92 | 0.083 | | no interpretable excess |
| triplet clustering, without and with gamma 4 (6, 7) | 2.93 / 1.91 / 1.34 and 2.63 / 1.75 / 1.27 | 0.034, 0.033 | 0.02 | triplet-frame co-occurrence pattern |
| whole triplet wrong in 5 % of reads (14) | 3.40 / 1.71 / 1.72 | 0.050 | 0.02 | triplet-frame co-occurrence pattern |
| triplet clustering, weak and strong class (15) | 2.18 / 1.56 / 1.20 | 0.082 | 0.07 | triplet-frame co-occurrence pattern |
| generic proximity (8) | 3.78 / 3.74 / 3.74 | 0.220 | 0.08 | proximity-like |
| triplet dependence, frame shifted by 1 or 2 (12, 13) | 1.34 / 3.04 / 1.97 and 2.02 / 1.42 / 3.26 | 0.182, 0.145 | 0.54, 0.14 | shifted frame |
| **GPT's hidden read classes**, alternating, contiguous, random high triplets (9, 10, 11) | 1.85 / 0.77 / 0.74; 1.86 / 1.78 / 1.76; 1.85 / 1.28 / 1.27 | 1.285 to 1.292 | 1.52 | cross-block structure |
| triplet clustering plus hidden classes (16) | 1.70 / 1.23 / 1.06 | 0.129 | 0.18 | triplet-frame co-occurrence pattern |

Hidden classes at weaker contrast (one replicate each, alternating): R0 = 1.03, 1.09, 1.16, 1.23, 1.47, 1.79 and G = 1.34, 0.97, 0.96, 1.04, 1.07, 1.36 for contrasts 0.2 to 0.9. The v0.2 rule gave "triplet-frame signature" for the alternating and for most random arrangements (median E = 3.1; E = 17 with the 0.05 floor in the alternating one) and "without signature" for the contiguous one.

**New in v0.4: D against its own null, and the geometry of (+)** (`analysis/triplet_scenarios.py`, 50,000 reads, 6 replicates per row, B = 100, means; scratch runs, C-102, C-103; `--geometry plus --null-B 100` reproduces rows of the same kind). "Above" is the share of replicates in which D is above the 97.5th percentile of its own null.

| scenario | (-) R0 / R1 / R2 | (-) D | D / null mean | above | (+) D / null mean | above |
|---|---|---|---|---|---|---|
| independent, rate 0.005 everywhere | 0.93 / 0.96 / 0.95 | 0.303 | 0.99 | 0.00 | 1.00 | 0.00 |
| independent, rate 0.02 | 1.01 / 1.01 / 1.01 | 0.069 | 0.90 | 0.00 | 0.90 | 0.00 |
| independent, rate 0.05 | 1.00 / 1.00 / 1.00 | 0.028 | 0.87 | 0.00 | 0.87 | 0.00 |
| **GPT parity profiles, hot 0.15 / cold 0.005 (C-99)** | 1.80 / 1.24 / 1.25 | 0.020 | 0.95 | 0.00 | 0.94 | 0.00 |
| GPT hidden classes, alternating (C-89) | 1.85 / 0.76 / 0.74 | 1.293 | 60.7 | 1.00 | 60.6 | 1.00 |
| triplet clustering | 3.00 / 1.93 / 1.34 | 0.037 | 1.24 | 0.83 | 1.28 | 0.67 |
| generic proximity | 3.79 / 3.75 / 3.74 | 0.222 | 7.6 | 1.00 | 7.7 | 1.00 |
| whole triplet wrong in 5 % of reads | 3.42 / 1.74 / 1.74 | 0.051 | 1.15 | 0.33 | 1.11 | 0.17 |

Reading: for independent errors the ratio is at most 1 at every rate and N tested, where the fixed thresholds of v0.3 gave a false structure label in about 10 of 100 replicates at rate 0.005 and 50,000 reads (C-100); parity profiles are invisible (the identifiability limit); hidden classes and proximity dependence stand out by a factor of 8 to 60; triplet-aligned dependence shows a ratio of only 1.1 to 1.3, which an exceedance rule alone would call "above the null", so any rule needs a margin that is **not set** (**[OPEN-1]**). Independent data give a ratio slightly below 1 at 0.02 and 0.05; the cause was not investigated. Not tested: unequal classes (90/10), more than two classes, a hexamer-specific pattern, rates of 1 % at 500,000 reads with the null, other pairs than the ones above (**[OPEN-4]**).

**Limits that travel with any result.** (a) z, null standard errors and everything else here treat reads as independent molecules; duplicated molecules make them anticonservative. (b) Conditioning on k_r loses power. (c) Read-level heterogeneity of the multiplicative gamma kind moves R by at most 0.08 (scenario 5); heterogeneity of the position profile is handled only by the cross-block diagnostic, which sees it when it is not exchangeable across triplets. (d) Q30 filter on every base (C-81, GPT's reading, not reproduced by Claude, D-12). (e) RT-PCR products: synthesis, RT, PCR and sequencing errors are not separable; a lost or duplicated whole triplet looks like a triplet-frame pattern. (f) **A hidden-class contribution that is small next to a large triplet excess is not flagged** (scenario 16: G = 0.18, label unchanged), and hidden classes with exchangeable hot triplets are not detectable at all. (g) All thresholds come from my 16 scenarios and GPT's one; GPT's implementation of its scenario reused my formulas for the statistic, so the thresholds are **not independently validated**. (h) `het_pos` and `cluhet_pos` are not implemented. **[OPEN-2: GPT's marginal-preserving parametric alternative is optional and not a condition of the freeze (GPT round 18); it would see hidden classes as dependence too.]**

**Further limits (v0.4).** (g) **Parity profiles**: hidden structure with balanced pairwise cross-block ratios gives R0 = 1.8 with D equal to its null (C-99); a pattern of this kind cannot be separated from a triplet-level event with these statistics. (h) D and G depend on the error rate and on N; D against its own null removes that for independent data but its margin is not set (C-100, C-102). (i) The simulated plus geometry mimics the 7 + hexamer + 6 layout with 15-triplet generators (C-103). (j) The paper itself assumes the same error rate at every position (C-97), the processed reads may be merged pairs (D-15), and the library PCR and RT-PCR are part of every error (C-93).

**No cross-validation, no bootstrap, no DeltaBIC.**

## 6. Recurrent error-haplotype count (indirect marker, descriptive)

Haplotype = the set of (window position, read base) over the errors of a read in S0-model. For each file and each of the groups of reads with exactly 1, exactly 2 and at least 3 errors: the number of distinct haplotypes, the multiplicity distribution, the largest multiplicity, the number of reads in haplotypes of multiplicity at least 2. **Primary number, fixed here: the number of reads in haplotypes of multiplicity at least 2 among reads with at least 3 errors.** The rest is descriptive.

**Null, exact:** each read keeps its observed number of errors; the error positions are drawn from the exact conditional law (weights w_j of section 5; `sample_conditional_bernoulli`, which is exact, whereas successive weighted sampling is not, C-83), and the substituted bases from the observed per-position substitution frequencies; B = 1000, seed 2. The report gives the observed value, the null mean, the ratio observed / null mean, and the 2.5th and 97.5th percentiles. **No mechanical label (v0.4, GPT round 19).** The report gives the observed value, the null mean, the ratio, the 2.5th and 97.5th percentiles, nothing else; the number is named "excess recurrence relative to the specified pooled-site conditional null" and is not called PCR jackpot or duplicates. The null does not keep the position profiles of hidden read classes, so a class structure can also raise the count. A percentile alone is never a label: with independent errors and gamma read heterogeneity the observed count was 1.3 % above the null mean yet above the 97.5th percentile (C-91). The primary S0-model number uses B = 10,000 (about 47 minutes per file at 500,000 reads, measured 0.28 s per draw), the other sets B = 1000.

This statistic asks about **repeated whole haplotypes**. It is **not** a test of within-triplet dependence (two reads may share a triplet pattern and differ elsewhere); that is section 5. Neither statistic separates PCR from chemistry. One primary statistic per file and no confirmatory p-values means no multiple-testing correction is applied; the table is descriptive. **[OPEN-3: the margin 1.10 of v0.3 is withdrawn together with the label; it came from four scenarios and no label is built on it. A later margin needs tests with low error rates, hidden classes with 90/10 proportions and several substitution biases (GPT round 19).]**

## 7. Unique-haplotype sensitivity (descriptive only)

Recompute R0, R1, R2 of section 5 on collapsed sets: (A) every haplotype with at least 3 errors counted once, reads with 1 or 2 errors and error-free reads keeping their observed counts (nothing is merged; GPT round 19); (B) every haplotype with at least 1 error counted once; error-free reads keep their observed count. **Report only the ratios.** No z, no p-value, no BIC and no null standard error, because after collapsing the exact null law no longer applies. A large difference between R0 of the collapsed and the read-weighted set means a few frequent haplotypes drive the result. This does not replace independent molecules.

## 8. Order of work and who verifies

1. Before the freeze, the second analyst supplies scenarios that were not built to break this specific rule (OPEN-4; GPT's hidden-class scenario of round 18 is in and reproduced, C-89); the pipeline scripts `analysis/track_b_*.py` (aligner with all-optima enumeration, set builders, rejected-read classes, recurrence statistics) are written and tested on synthetic data and listed here by name and commit. Already in place and tested: `analysis/within_triplet_test.py` (statistic, frames, cross-block spread with bookkeeping, D against its null, descriptive report, geometry constants, exact sampler; proposed labels inactive), `analysis/triplet_scenarios.py` (19 scenarios, `--geometry plus`, `--null-B`). 2. Freeze (`PREREG FROZEN`). 3. Run on the maintainer's machine, `python3 -I`, zip read in place, nothing extracted or executed. Measured at 500,000 synthetic reads: the three-frame scan takes 0.3 s. 4. Tables first (section 4), then sections 5 to 7; every output file carries the commit hash, the zip sha256, B and the seeds. 5. `RESULTS.md` states what was done, what was not done and the label of each output. 6. The other analyst, or an agent that did not write the code, reproduces the headline numbers before they enter the ledger. A positive result that fails a criterion here is not reported as positive.

**Still open before the freeze (GPT round 19):** (1) calibration of D against its null: false-exceedance rates and margins under independent errors at several rates (0.5 % to 5 %) and N (50,000 to 500,000), parity profiles, unequal (90/10) and more than two hidden classes, the plus geometry with a hexamer-specific pattern; (2) a decision whether the labels return at all or the report stays numeric; (3) an independent generator by the second analyst for these scenarios (OPEN-4); (4) the track_b scripts below, with tests. Until then **no positive result of gate 2 is reported as evidence of triplet clustering.**

## 9. Robustness checks (labelled, never the headline)

The frames R1 and R2 and the cross-block diagnostic are part of section 5, not extras. Further: the hexamer treated as two triplets; the pseudocount of D moved to 0.1 and 1; the null of D with B = 1000 against a second seed; sets S0-direct, S1, S2 against S0-model; a wider band than the exact one is not needed (the band is exact); the byQT and by5TU files compared descriptively; recurrence null with B = 1000 and a second seed.

## 10. What is not done and why

No raw-FASTQ analysis (about 20 GB, Dryad login). The three bases removed before the FASTA files cannot identify molecules (64 values). The raw FASTQ could still be needed to see the effect of the Q30 filter; that is a **separate decision**, to be taken after Track B, not part of this PREREG. No molecule-level or replicate analysis. No toy-model parameter claim.

## 11. Known unknowns

The Supplementary Materials were read in part by Claude (pages 8, 9, 11, 51, 75, 76 and keyword contexts; not all 90 pages; GPT could not take the file): library preparation by custom PCR primers with Illumina adapters, NNN and six-base barcodes (C-93, C-94, C-96), no UMI in the text layer (C-94), Q30 on every base for the (+)/(-) data (C-95); not read: the rest of the 90 pages, figure images. The Dryad README statements (R1 only for the self data, the first three bases removed, Cutadapt demultiplexing) are GPT's direct reading and are not reproduced by Claude; the Q30 statement is now supported by the Supplement (C-95), while the Supplement says paired-end reads were merged with PEAR (D-15, open). Whether the processed reads are merged pairs is unknown. Which file corresponds to which paper number beyond the two tested in Track A (C-70). Why 82.5 % of QTplusbyQT_defhex reads fail the filter (section 3 is meant to answer it). The seventh nucleotide after the 3' index (C-78). How closely real data resemble my synthetic scenarios. Whether read classes with different position profiles exist in the real data (the cross-block diagnostic is the only handle on this). The authors' own positional fidelity (BBMap and mpileup) is not reproduced here.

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

### v0.2 to v0.3 (commit of round 18)

| section | v0.2 text | v0.3 text | reason |
|---|---|---|---|
| 1, 5 | labels "excess with / without a triplet-frame signature" decided by R0 and E | seven pattern labels with a cross-block diagnostic (D, G); wording "co-occurrence pattern", never dependence or mechanism | GPT's two hidden read classes gave R0 = 1.86 with both controls below 1 and the v0.2 rule called it a signature (C-89) |
| 5 | E = (R0 - 1) / max(max(R1, R2) - 1, 0.05) | E only if max(R1, R2) - 1 >= 0.05, else NOT ESTIMABLE; R0, R1, R2, D, G always reported | the floor manufactured E = 17 (GPT round 18); my helper used a floor of 1e-9, not the registered 0.05 (X-40) |
| 5 | thresholds 1.15, 1.6, 1.15 "sit between groups" | seven thresholds, all OPEN, validated on my 16 scenarios and GPT's one only; limit (g) stated | GPT round 18, question 2 |
| 3 | S0-literal "the authors' definition" | S0-direct, with the statement that the authors use BBMap and mpileup | X-41, GPT round 18 |
| 3 | band 3 | exact adaptive band | GPT round 18 |
| 3 | repeated primers only checked in D1 minus D2 | D2-repeat flag, kept out of S0-model, S1, S2 | the notebook takes the first occurrence (`seq.index`, C-92) |
| 6 | label by the 97.5th percentile of B = 1000 | ratio >= 1.10 and above the 97.5th percentile, rerun with B = 10,000; label wording changed | C-91; GPT round 18, question 4 |
| 8, 9, 11 | independent generator "to be written" | GPT's scenario reproduced; scenarios not built to break the rule still wanted; robustness list extended; identifiability limit and the unreproduced authors' method in the unknowns | GPT round 18, row 8 to 11 |

### v0.3 to v0.4 (commit of round 19)

| section | v0.3 text | v0.4 text | reason |
|---|---|---|---|
| 1, 5 | seven pattern labels with thresholds | numbers only; labels kept as an inactive proposal; D against its own null (B >= 1000) always reported | independent errors at rate 0.005 and 50,000 reads got a structure label in about 10 of 100 replicates (C-100); parity profiles get the triplet-frame label (C-99); X-43 |
| 5 | "only structure that is not exchangeable across triplets can be detected" | D does not detect every hidden class or non-exchangeable pattern; parity scenario stated | GPT round 19; X-42 |
| 5 | D drops the pairs with O = 0 | pseudocount 0.5, all pairs kept; counts of pairs, O = 0, E = 0 reported; D_drop0 only to reproduce C-90 | GPT round 19; C-101 |
| 5 | 15-triplet scenarios only | plus geometry (7 + hexamer + 6, 13 triplets, 78 pairs) in code and simulation | GPT round 19; C-103 |
| 3 | band: d not defined | d = abs(span length - reference length) | GPT round 19 |
| 3 | primer repeat checked for D2 reads | the check applies to all reads of S1 and S2 (spans 72 to 76 included); S0-direct reported with and without D2-repeat reads | GPT round 19 |
| 6 | label at ratio >= 1.10 and above the 97.5th percentile | no label; numbers only; margin withdrawn | GPT round 19 (OPEN-3) |
| 7 | method A not specific about reads with 1 or 2 errors | those reads keep their observed counts | GPT round 19 |
| 9 | label thresholds moved by 25 % | pseudocount 0.1 and 1; null with a second seed | labels inactive |
| 11 | Supplement not opened; Q30 only GPT's reading | Supplement partly read; Q30 supported (C-95); no UMI in the text layer (C-94); barcodes identified (C-96); merged-pair conflict D-15 | the maintainer attached the PDF |
