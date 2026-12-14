# PREREG: gate 2, Track B (draft v0.1, 2026-12-15)

**Status: DRAFT. Not frozen.** Nothing in this file has been computed on real reads. It becomes binding when a commit whose message starts with `PREREG FROZEN` follows (1) GPT's item-by-item review and (2) the maintainer's approval. Changes after that go in a new commit with a reason, listed in section 12. Items marked **[OPEN]** are decisions asked of the reviewer.

Written by Claude (round 16) from the plan (`analysis/qt45_fastq_plan.md`), `analysis/gate2_agent_prompt.md` stage B, and GPT's round-16 critique (`rounds/raw/round16_gpt_reply_fa.md`). Ledger references: C-xx are in `ledger/claims.yaml`.

## 1. What this can and cannot show

The seven processed FASTA files carry no per-molecule identifier (C-78), no replicates (each file is its own indexed library, C-79) and no base qualities (C-81). So **independent molecules cannot be identified, PATH 1 and PATH 3 of the plan cannot be run, and PATH 2 has no family ids** (C-57, C-51). Everything below is a **read-level** analysis. A read-level result can describe the data and can say whether the data are consistent with a model treating reads as independent. It cannot be molecule-level evidence and cannot say that clustering of errors within triplets is supported.

| output | allowed conclusion |
|---|---|
| 4. descriptive profile | direct report of the data |
| 5. read-weighted model comparison (`ind_pos` vs `clu_pos`) | "consistent with", "inconsistent with" or "undetermined"; named *read-level exploratory model comparison* |
| 6. recurrent error-haplotype count | indirect evidence of repetition (PCR jackpot, hot spots, other non-independent processes); never "PCR duplicates" |
| molecule-level conclusion | **not determinable with the current data** |

**Forbidden in any report from this PREREG:** "clustering supported", "molecule-level evidence", any p-value or interval computed under read independence presented as confirmatory evidence (they may be reported, labelled "anticonservative, read-independence assumed"), and any statement that the toy-model parameters are confirmed or refuted.

## 2. Data

`fidelity_zenodo.zip` (md5 `80e57bd2dc2b5eed17f11abb6bb4c71a`, sha256 `55ef6094a1ec706d34535acd329ef5ddcb9a9ef1adb29b780930efb15eda95ee`), the seven files of `self_analysis_zenodo/processed_self`: QTminusby5TU_NNN, QTminusby5TU_def, QTminusbyQT_NNN, QTminusbyQT_def, QTplusby5TU_def, QTplusby5TU_defhex, QTplusbyQT_defhex (3,778,487 reads, C-74). **Each file is analysed separately. Files are never pooled and never called replicates** (conditions differ). The QT45 files are the focus; the 5TU files are reported with the same pipeline as comparison, not as controls for an error floor.

References: `QT45plusref` and `QT45minusref`, 74 nt (`TA.CORRECT`). Analysis window = positions `[13:58]` of the 74-nt span (45 nt), numbered 1 to 45 as in Fig. 4D. **(-) product:** 15 triplets from window position 1, the frame printed in Fig. 4D (C-77); a frame shifted by one nucleotide is a labelled robustness check only. **(+) product:** 7 triplets, the pre-joined hexamer AUUGAU (window positions 22 to 27), 6 triplets: 13 triplet columns plus the hexamer reported separately (0 to 6 wrong nucleotides); the hexamer as two triplets is a labelled sensitivity analysis only (C-64).

## 3. Read sets and denominators

Three denominators are kept for every file and every table: **D1** all records of the file; **D2** reads kept by the authors' filter (both primer sites exact as substrings, the extracted span exactly 74 nt; `TA.authors_filter`); **D3** the reads usable in the analysis set in question (after the rules of that set).

**Analysis sets.**
- **S0, primary:** D2 reads, position-by-position comparison of the 74-nt span with the reference (no alignment; the length variation of the kept reads is outside the span, C-82).
- **S1, tolerant primers (sensitivity):** both primer sites allowed one mismatch each, span exactly 74 nt.
- **S2, indel-tolerant (sensitivity):** primer sites exact, span 72 to 76 nt, banded global alignment of the span to the reference (band 3, unit costs, ties broken by preferring a mismatch to a gap, then the leftmost gap); also run on the S0 reads to count compensating insertion-deletion pairs inside the span.
- **S3, rejected reads (classification only):** D1 minus D2, no model.

**Rejected-read classification** (needed because only 17.5 % of QTplusbyQT_defhex reads pass, C-74). Flags per record: LEFT present, RIGHT present, LEFT more than once, RIGHT more than once, RIGHT before LEFT, span length. Report (i) mutually exclusive classes by first match in this order: no LEFT and no RIGHT; LEFT only; RIGHT only; both present but RIGHT before LEFT; either site more than once (ambiguous); both present in order with span not 74 (with the span-length histogram); (ii) the cross-table of the flags, because one read can have several problems; (iii) the record-length histogram per class. Where S1 or S2 recover reads, report how many.

## 4. Descriptive profile (primary, no model)

For each file and each of D1, D2, D3(S0), D3(S1), D3(S2): read counts and shares; error count at each of the 45 positions; substitution matrix (reference base to read base) per position; number of reads with 0, 1, 2, 3 or more errors; per triplet, the number of reads with 0, 1, 2, 3 errors; the hexamer error count separately for (+); insertion and deletion counts and positions (S2); length classes (full length, short, long, unalignable). An error is a mismatch in the window; a deletion counts as an error in S2 only. Tables are written before any model is fitted.

**Error floor.** There is no known-sequence control in the archive (the HHz sets are product data of another experiment). The floor is reported as **unknown** and nothing is subtracted. A uniform independent floor would make clustering harder to see, so a negative result for clustering is weaker than a positive one.

## 5. Read-weighted model comparison (exploratory)

On the N x T matrix of S0 (triplet error counts 0 to 3; (-) T = 15, (+) T = 13), per file: `compare(counts, models=ALL_MODELS)` (six models). **One primary pair, fixed here: `ind_pos` against `clu_pos`** (k = T against k = T + 2); any other pair is descriptive only and Holm-adjusted if a p-value is shown. `parametric_delta_bic(counts, null="ind_pos", alt="clu_pos", B=2000, seed=1)` **without** `families=` (no family ids exist). Report B, seed, p, p_mc, p_se, the estimated cluster parameters and m = `bootstrap_m(counts, B=2000, seed=1)["m"]`.

Labels, applied mechanically to DeltaBIC = BIC(`ind_pos`) minus BIC(`clu_pos`): at least 10 gives "the read-level data are consistent with `clu_pos`"; between -10 and 10 gives "undetermined"; at most -10 gives "consistent with `ind_pos`". These labels are descriptive. **[OPEN-1: is 10 the right threshold, or should the label be "undetermined" whenever the S1 or S2 result differs?]** A label counts as robust only if it is the same in S0, S1 and S2.

Limits that must travel with any result: (a) BIC, the bootstrap and p-values assume independent reads and are anticonservative when PCR or RT copies exist; (b) `het` and `cluhet` are not position-adjusted and `het_pos`, `cluhet_pos` are **not implemented** (C-65), so a preference for `clu_pos` cannot be read as clustering beyond heterogeneity between molecules; **[OPEN-2: implement `het_pos` and `cluhet_pos` before the run, or keep this stated limit?]** (c) the processed reads passed a Q30 filter on every base (C-81), which removes error-prone reads and may change clustering; (d) the reads are RT-PCR products, so synthesis errors cannot be separated from RT, PCR and sequencing errors.

**No cross-validation.** Random folds over reads would put copies of one sequence in both train and test, and reads are not exchangeable units here.

## 6. Recurrent error-haplotype count (indirect marker)

Haplotype = the set of (window position, read base) over the mismatches of a read in S0. For each file, for reads with 1, 2 and at least 3 errors separately (the threshold of 3 is pre-set; the 1 and 2 groups are reported, not dropped, because they show how hot spots collide): the number of distinct haplotypes, the distribution of multiplicities, the largest multiplicity, and the number of reads that belong to haplotypes of multiplicity at least 2.

**Null (conditional on the error count of each read):** keep every read's observed number of errors; redraw the error positions without replacement with weights proportional to the observed per-position error odds q_j / (1 - q_j), and the substituted base from the observed per-position substitution frequencies; B = 1000 replicates, seed 2. Compare the three statistics (reads in repeated haplotypes, largest multiplicity, distinct haplotypes) of the groups with at least 3 errors with the null distribution. Question asked: **are there more repeated multi-error haplotypes than independent positions with these position-specific rates give?** A yes means the data are consistent with a non-independent process in making or copying reads (PCR jackpot, RT, hot spots that the position-wise null does not capture, within-triplet clustering). It is never reported as PCR duplicates. **[OPEN-3: is a null conditional on the error count the right one, given that within-triplet clustering would also raise recurrence?]**

## 7. Unique-haplotype sensitivity (not deduplication)

Refit the section 5 pair with multiplicities capped: (A) each haplotype with at least 3 errors counts once; (B) each haplotype with at least 1 error counts once; reads without errors keep their observed count. Report DeltaBIC and m beside the read-weighted ones. A large difference means a few frequent haplotypes drive the read-weighted result. This does not replace independent molecules, because several independent molecules can share one sequence.

## 8. Order of work and who verifies

1. Pipeline scripts (`analysis/track_b_*.py`) are written and tested on synthetic data before the freeze, and are listed here by name and by commit hash at freeze time. 2. Freeze (`PREREG FROZEN`). 3. Run on the maintainer's machine, `python3 -I`, zip read in place, nothing extracted or executed. 4. Tables first (section 4), then sections 5 to 7; every output file is written with the commit hash, the zip sha256, B and the seeds. Run time on the cloud machine for scale: the primary bootstrap takes about 0.3 s per replicate at 500,000 reads (B = 2000 is about 12 minutes per file); `compare` with all six models takes minutes at that size because of the beta-binomial fits. 5. `RESULTS.md` states what was done, what was not done and the label of each output. 6. The other analyst (or an agent that did not write the code) reproduces the headline numbers before they enter the ledger. A positive result that fails any criterion here is not reported as positive.

## 9. Robustness checks (labelled, never the headline)

Shifted (-) frame by one nucleotide; hexamer as two triplets; S1 and S2 sets; the three byQT files and the four by5TU files compared descriptively; sensitivity of the section 5 label to B and the seed.

## 10. What is not done and why

No raw-FASTQ analysis (20 GB, Dryad login): the three bases removed before the FASTA files cannot be a molecule identifier (64 values), and the Q30 effect needs a separate decision (C-81, round 16). No molecule-level or replicate analysis. No toy-model parameter claim.

## 11. Known unknowns

Supplementary Methods not opened (library preparation, kit use, UMI: C-79, C-81); which file corresponds to which paper number beyond the two tested in Track A (C-70); why 82.5 % of QTplusbyQT_defhex reads fail the filter (section 3 is meant to answer it); whether the one-nucleotide tail variation reflects the library preparation (C-78); the real MAPQ effect in the authors' parser (C-73, irrelevant here because Track B does not use mpileup).

## 12. Amendments

(none yet)
