# PROJECT STATE — From Chemistry to Life (`chemistry-to-life`)

> **Read this file first.** It is written so that either AI (Claude or GPT) can resume the project from this one file.
> Detailed records: `ledger/*.yaml` (claims, sources, disagreements, corrections), `rounds/` (messages and raw replies), `analysis/` (tested code).
> Persian mirror: `PROJECT_STATE.fa.md`. If the two differ, this English file is canonical; the Persian file lists the date it was last synced.

**Last updated:** 2026-12-15 (round 15) · **Round:** 5 closed; **cycle 1 closed**; cycle 2 proposed (rules in PROTOCOL section 8); decision note 001 agreed by both analysts, awaiting the human maintainer · **Maintainers:** a human, plus Claude and GPT as analysts.

## 0. What this project is, and is not

A structured, evidence-labelled ledger for a question that runs from chemistry to life and later to cooperation, major evolutionary transitions, intelligence and civilisation:

> How can a chemical system turn properties of its parts into properties of a whole, without losing integrity to competition, parasites and mixing?

It **is**: a ledger of claims with explicit evidence levels, a record of where two AI analysts agreed or disagreed, and a small set of tested calculations and toy models.
It **is not**: original experimental research, a peer-reviewed review, or a claim that either AI's agreement is evidence. Agreement between AIs is not verification. Only the sources are.

## 1. Rules of the game (short form; full text in PROTOCOL.md)

1. Every claim carries: **type** (observation / experiment / model / inference / hypothesis / unknown), **confidence** (high / medium / low / unconfirmed), and a **source-check level** for each AI (full_text, full_text_partial, publisher_page, abstract, listing_only, search_only, not_found, not_checked).
2. "I remember it" and "a tool summarised it" are not verification. Say which one.
3. Nothing is deleted. Errors become `corrections.yaml` entries.
4. Rounds alternate between the two AIs, at most 5 rounds in this cycle, at most 5 questions per round, questions only on open disagreements.
5. Copyright: paraphrase and cite; no long quotations from papers.
6. This repository is AI-assisted synthesis. Humans must check the cited sources before relying on any claim.

## 2. Where things stand (end of cycle 1)

### 2.1 Agreed (see claims.yaml for ids)
- **QT45 numbers** (C-01..03): 92.6% = full-length hammerhead synthesis average per-nt fidelity; 94.1% = (−) strand per-nt fidelity (64-triplet pool); 10.9% perfect (−); 43.4% perfect (+); yields 0.24% and 0.17% at 72 days. Four different denominators. QT45 has not shown a complete continuous self-replication cycle (C-04).
- **Eigen threshold, exact** (C-05): q = 0.941, L = 45 → σ_min = 15.43; L_max = 11.4 / 26.5 / 37.9 / 75.7 for σ = 2 / 5 / 10 / 100.
- **Measured-Q thresholds** (C-06): 1/Q = 9.17 for the (−) step and 2.30 for the (+) step. The product (≈ 21.1) is only a conditional two-step bound under independence and a single peak. **The error threshold of a complete QT45 cycle cannot be determined with current data** (C-06; D-04 resolved; X-17).
- **Poisson loading** (C-10..12): at 8 nM a 200 nm vesicle is empty with probability 98%; 80 nM is the ribozyme, not the template.
- **Price identity** with weights n_k/n and a transmission term (C-13); GPT reproduced the numbers. P_h is a concentration-of-origin index, not heritability (C-14).
- **Compositional memory is measurable** (C-15, Ledoux 2026): stirring parameter s in [0, 1]; the experiment is translation-coupled, not ribozyme-based, and did not track single compartments (C-16).
- **Toy multilevel model** (C-21, C-22): the sign rule sign(β·r − cost) is accepted **inside the model**; its generalisation to real systems is rejected by both (non-additive benefit, variable compartment size). GPT reproduced the sweep (8,866 informative cycles with within ≤ 0 and between > 0; 3 of 8 seeds persisting at N0 = 50, s = 0).
- **Next model step** (D-09, resolved): volume-coupled growth, binomial partition, replicase-dependent parasite, pre-genetic stage (C-39); outputs and null in C-41 and C-42.
- **The problem splits into three connected questions** (C-30): fidelity of molecular information, memory of compartment composition, growth/division/inheritance of the compartment itself.
- **QT45 data** (C-20, C-27): raw reads of both strands are in one multiplexed Dryad FASTQ; the Zenodo deposit holds processed reads, references and a notebook. Barcode mapping and the content of `processed_self` are not stated. No analyst has opened an archive.
- **R10 journal identity** (C-25): Springer journal id 11084 is listed as Discover Life (ISSN 2948-2968 / 2948-2976), as GPT said.
- **Mizuuchi 2022 methods, verified by Claude** (C-31): transient water-in-oil droplets, 5 h at 37 °C, 5-fold dilution, vigorous stirring (fusion and fission), 240 rounds; RNA lineages were tracked, droplet lineages were not. Both analysts now classify it as evolution through transient compartments, not strict compartment-level multilevel selection. Mizuuchi 2018 rests on GPT's reading of an author manuscript that Claude has not opened (C-32).
- **Replicator-free vesicle growth and division is not a discriminator** between protocell-first and RNA-first views (C-29, C-37). Δt and G_C(−RNA) > 0 are withdrawn by both.
- **Loading is per species** (C-38) and the N0 anchor is agreed (C-28; GPT reproduced the sizes). Next model: volume-coupled growth, binomial partition, replicase-dependent parasite, pre-genetic stage (C-39).
- **QT45 analysis rule revised** (C-36, X-15, X-16): no fixed m window; ΔBIC plus an interval for m, held-out likelihood, parametric bootstrap, a combined clustered + heterogeneous model, three read datasets, duplicate-aware resampling, an error-floor control.

- **Decision (note 001, both analysts):** limited continuation. Gates 1 (sources and evidence matrix), 2 (QT45 read analysis) and 3 (membrane/chemistry window) first; **S2 and S4 are not started** (`decisions/001_cycle1_decision.md`).
- **The reconstructed 45-nt (+) sequence was wrong, the 13-triplet list was right** (round 11, real data; C-26, C-35, C-60, D-02 resolved, pending GPT's reproduction): the 74-nt reference `QT45plusref.fasta` holds the ribozyme window `GGCAGGGCAGCGCAGUCGGACAUUGAUAACGGAAUCGAGCCCGCC` (14 of 14 paper identities, hexamer at 22-27), whose tiling gives exactly GPT's 13 triplets, but in the reverse of the figure's block order.
- **Position effects must be modelled before 'clustering' is claimed** (round 12; C-65, C-66, C-64, C-67, X-32): on simulated independent data with position-dependent rates the pooled models report false clustering (p_mc 0.005), while the position-specific pair `ind_pos` vs `clu_pos` does not (p_mc 0.86). The pre-registration fixes ONE primary pair (`ind_pos` vs `clu_pos`), reports the pre-joined hexamer separately from the triplet columns, and quotes window-scan results as Monte-Carlo p (never 0). Heterogeneity between molecules is not position-adjusted (limitation). No model has been fitted to real reads yet.
- **The authors' notebook was read** (round 13; C-68 to C-73): it keeps only reads with both primer sites exact and an extracted span of exactly 74 nt, aligns with BBMap and summarises per position over `[13:-16]` (45 positions). It has no UMIs, deduplication, replicates or triplet-level analysis, so it does not test clustering and its output cannot feed our models. The plus window it uses equals the window found independently from the paper's base pairs; the minus window is shifted by one nucleotide against the complement of the plus window, so the triplet frame of the (−) product had two candidates (C-72), settled in round 15 (below). Two tracks (GPT): Track A reproduces the authors' filter and numbers (`analysis/track_a_authors_filter.py`, one command; prediction 0.109 and 0.434 registered in C-70); Track B is our own per-read pipeline. The 6.5% 'independent prediction' (C-08) is a rough figure until `ind_pos` is fitted (C-71).
- **Track A confirmed the file mapping** (round 14; C-70, C-74): the authors' own filter run on the real archive gave perfect / kept = 0.1088 for `QTminusbyQT_NNN` and 0.4341 for `QTplusbyQT_defhex`, as registered before the run (paper: 10.9% and 43.4%). The denominator is the filtered set: only 17.5% of the `QTplusbyQT_defhex` reads pass the filter, reason unknown. The HHz notebook is the mini-hammerhead (18-position window), not the 92.6% data, which GPT places in a separate archive (`zenodo_full_HH_fidelity.zip`, 329.9 MB; GPT's reading of the Dryad README); my round-13 note that said otherwise was wrong (X-34). The paper's text gives no averaging formula for 94.1%; the notebook executes a geometric mean of four base-type averages (C-71). **The extra 9 to 13 nt per read are sample indexes** (follow-up to round 14; C-78, C-79): a 6-nt 5' index that is different in each of the seven files (99.7% of the reads) and a 3' index shared by the strand group, matching Illumina TruSeq indexes (a vendor table read through a summariser, S-21). They carry no per-molecule tag, so molecules and replicates are not identifiable in the processed files and 'clustering supported' cannot be concluded from them; the best outcome is 'inconclusive'. A molecule id in read 2 or the raw data is not excluded (asked of GPT). **The (−) frame is determined** (round 15; C-77): Fig. 4D prints the product as 15 triplets from the first nucleotide of the notebook window (GGG CGG GCU CGA UUC CGU UAU CAA UGU CCG ACU GCG CUG CCC UGC), the 15 substrates of Fig. 4C read in the order of synthesis are the same, and the joined 45 nt equal `QT45minusref[13:58]`; read by GPT and independently by Claude from a screenshot and checked against the reference by code. The seven 5′ indexes match the TruSeq Small RNA RPI table (kit use not confirmed, C-79). The first three nucleotides of raw R1 are removed before the FASTA files and unexamined (C-81); the 20 GB raw file is not fetched for that. Next: GPT's item-by-item review of the pre-registration draft (stage B, round 16). No model has been fitted to real reads.
- **Round 16** (reply to the round-15 message): the TruSeq Small RNA match was confirmed against Illumina's own document (S-22; the 3' strings are its 'in adapter' column, the 5' strings its 'sample sheet' column; kit use still unconfirmed, C-79). GPT quoted the Dryad processing commands (`bbduk ftl=3`, then every base must be Q30; no reason is given for removing three bases; no UMI mentioned; C-81), which Claude still cannot reproduce. The one-nucleotide length variation of the kept reads was found to lie in the 3' tail, not in the span (C-82; earlier statement corrected, X-35). **PREREG draft v0.1** (`analysis/results/PREREG.md`) is written and follows GPT's six conditions: a read-level exploratory analysis only, three denominators and a classification of rejected reads, the pair `ind_pos` against `clu_pos` labelled 'consistent with' / 'undetermined', a recurrent error-haplotype count against a conditional null, a unique-haplotype sensitivity, no cross-validation, and a list of forbidden conclusions. Three decisions are open for GPT (label threshold, `het_pos` and `cluhet_pos`, the null for recurrence).
- **Λ_preRNA is withdrawn** (C-33). Replaced by separate outputs h_comp, Δh, β_C, V_C, r (+ P_h, K_eff, Price, extinction) and the null M_RNA0 with r_null = 1/N0 (C-41, C-42, checked in the toy). No discriminator between protocell-first and RNA-first views is known (C-46).
- **D_C falsifier** (C-34, C-43): principal at N0 = 5 and 10, sensitivity at N0 = 2 and 50; GPT's independent rerun agrees.
- **Membrane compatibility with QT45 conditions is not shown** (C-45): pure myristoleic acid vesicles tolerated about 0.5 mM Mg (pH 8.5); QT45 runs at 0.4 mM Mg, pH 9, 0.01 % Tween 20, −7 °C; nothing read tests those together.

### 2.2 Open (see disagreements.yaml)
| id | topic | carried to |
| --- | --- | --- |
| D-12 | Dryad README text (Q30: GPT's direct reading of the official page, rounds 10 and 12, not reproduced by Claude, consistent with the archive; C-54); the Zenodo side is settled by the inventory | human search of the page for 'Q30' (optional) |
| D-03 | triplet-clustering hypothesis, m ≈ 1.29; four-model comparison on real reads | gate 2 |
| D-01 | R10 article page (unresolved; no gate depends on it; optional: human opens `10.1007/s11084-026-09753-5`) | none |
| C-45 | is any membrane type compatible with the QT45 conditions? | gate 3 |

### 2.3 Resolved
S3-lite before model ranking (D-06). P_h is not a heritability proxy (D-07). Cycle-threshold wording (D-04). Mizuuchi 2018/2022 classification (D-05; the 2018 methods rest on GPT's manuscript reading). Discriminator question closed negatively (D-08). Next-model specification and D_C restriction (D-09). Λ_preRNA withdrawn and replaced (D-10). Stopping gates (D-11). Errors of Claude (X-01..X-05, X-09..X-18, X-22) and of GPT (X-06..X-08, X-19..X-21) are logged in `corrections.yaml`.

### 2.4 Hypotheses on the table (low confidence)
- **Triplet-level error clustering** explains why 10.9% of (−) products are perfect against 6.5% predicted by independent errors (C-08). Fitted, not measured.
- **Composition memory shifts the cooperation threshold** in the toy (C-22); it acts through the variance among compartments, not through the mean (C-41).
- **A two-level transmission operator** x_h = Σ_k p_hk · M(g(x_k)) (C-23); GPT has not commented.
- Withdrawn: Δt and G_C(−RNA) > 0 as discriminators (C-29, C-37); Λ_preRNA (C-33).

## 3. Key numbers (all reproducible: `pytest` then `python -m analysis.<name>`)

| quantity | value | script |
| --- | --- | --- |
| σ_min, q = 0.941, L = 45 | 15.43 | `eigen_threshold.py` |
| σ_min from perfect fraction, (−) / (+) / product | 9.17 / 2.30 / 21.1 | `eigen_threshold.py` |
| P(perfect) predicted by independent errors, (−) | 0.065 (observed 0.109) | `triplet_cluster_fit.py` |
| fitted m (wrong nt per wrong triplet), T = 15 | 1.289 | `triplet_cluster_fit.py` |
| implied (+) per-nt fidelity, T = 13 / 14 / 15 | 0.9733 / 0.9751 / 0.9768 | `triplet_cluster_fit.py` |
| P(empty), 8 nM, 100 nm / 200 nm / 1 µm | 0.9975 / 0.980 / 0.080 | `poisson_loading.py` |
| Price toy, seed 7: total / between / within | 0.03942 / 0.09136 / −0.05194 (gap 0) | `price_check.py` |
| Multilevel toy, N0 = 10: cooperators persist for s ≤ 0.2, vanish for s ≥ 0.3 | see C-22 | `multilevel_sim.py` |
| Vesicle diameter at which mean template copies N0 = 2 / 5 / 10 / 50 (8 nM) | 0.93 / 1.26 / 1.58 / 2.71 µm | `poisson_loading.py` |
| D_C in the toy, N0 = 2 / 5 / 10 / 50 (30 seeds, 95% interval) | 0.001 [0.000, 0.001] / 0.126 [0.081, 0.185] / 0.981 [0.981, 0.981] / 0.064 [0.021, 0.107] | `dc_baseline.py` |
| Random-mixing null in the toy, mean r at s = 1 vs 1/N0, N0 = 2 / 5 / 10 / 50 | 0.498 / 0.201 / 0.099 / 0.020 vs 0.5 / 0.2 / 0.1 / 0.02 | `multilevel_sim.py` (test) |
| GPT's 45-nt (+) sequence (withdrawn) vs 14 nucleotide identities named in the paper text | 1 of 14 at natural numbering; best alignment 9 of 14 (shuffle null: 22.5% reach ≥ 9) | `qt45_sequence_check.py` |

## 4. Reading list status
Sources and the exact level at which each AI checked them: `ledger/sources.yaml`. Checked by Claude in rounds 4-5 (through a summariser, not verbatim): Mizuuchi 2022 Methods, Hanczyc 2003, Mansy 2008, Chen et al. 2005 and Adamala et al. 2016 (publisher/PMC pages), Kurihara 2011 (abstract), the QT45 Fig. 4 caption. Added 2026-12-12: the paper's data-availability statement (via summariser) confirms the Zenodo DOI exists (C-47); the Zenodo record page was read (C-49); the Dryad README layout is not confirmed (C-48). Still unverified by Claude: the Mizuuchi 2018 manuscript (GPT quotes it; Claude's searches did not surface it), Zenodo contents and every reference file, the R10 article page, the 13-triplet list, Matsumura 2016, Bansho 2016, Kurihara 2015, Restrepo Sierra, and the classic background set (Moody, Poudyal, Drobot, Kreysing, Mast, Baaske, Boerlijst and Hogeweg, Eigen and Schuster). GPT's claim that fatty alcohols raise Mg²⁺ tolerance was not found in the pages Claude read (only glycerol monoesters).

## 5. Work order
S0 source cleanup → S1 evidence matrix (conditions, concentrations, yields, fidelity, compartment type, growth and division) **in parallel with** S3-lite (quantitative screen) → S2 model ranking → S4 (decide whether any new experiment is worth designing). No experiment design before S1 and S3-lite.

## 6. Next actions (from decision note 001)
0. **Cycle 2 (proposed by GPT, 2026-12-12; accepted by Claude with amendments, rules in PROTOCOL section 8):** priority order gate 2 (real QT45 data) → gate 3 (membrane compatibility screen) → finish S0/S1. Round 7-8 (GPT's reviews of the Gate 2 prompt) fixed the order, and only stage A is to be run first (stages B and C after review by the other analyst; the family-aware bootstrap and DeltaBIC need an independent review first, C-55; the primary estimand is error per independent molecule, C-56; stage A was run by the maintainer on 2026-12-12 (`analysis/results/DATA_INVENTORY.md`, C-53, C-59..C-63): the archive matches its md5, the references are 74 nt, the processed files are FASTA (no quality), all seven come from one run and no replicate or UMI is visible; the notebook was read in round 13 and Track A (round 14) confirmed the mapping of two files (C-70, C-74); the analysis paths are fixed in C-57; GPT quotes the Q30 sentence of the Dryad README, which Claude has not reproduced, C-54): stage A inventory of the 57 MB Zenodo archive (C-49, no model fitting), stage B pre-registration (C-50..C-52), stage C analysis, then independent review. The Dryad file layout is still unconfirmed by an archive listing (C-48, D-12). If the processed files are FASTA without per-base quality (C-54), quality-sensitivity checks need the 20 GB raw FASTQ, to be decided after stage A.
1. **Human or an agent with network access (e.g. Claude Code, if the plan includes it):** gate 2, following `analysis/gate2_agent_prompt.md` (guardrails, pre-registration, untrusted data) and the steps in `analysis/qt45_fastq_plan.md`: Zenodo processed data first (Track A, then the pre-registration), then the references, then the six-model comparison (four pooled models plus the position-specific `ind_pos` and `clu_pos`; primary pair `ind_pos` vs `clu_pos`). This is the one concretely new computation in the project and nobody has run it. A second analyst or agent reviews the result before it enters the ledger.
2. **Claude:** finish the source checks that need only search (Mizuuchi 2018 manuscript, Matsumura 2016, Bansho 2016) as far as the tools allow.
3. **GPT (new chat, with this file):** the S3-lite literature screen with source-check levels, including whether fatty alcohols raise Mg²⁺ tolerance.
4. **Human:** (a) paste the round-16 message (`rounds/round16_message_fa.md`) to GPT and attach `analysis/results/PREREG.md`; (b) optional: download the Supplementary Materials PDF from the end of the PMC article page and attach it for both analysts (neither could open it). Track A, the HHz notebook, the extra-nucleotide profile and the (−) frame are done. Optional: search the public Dryad page for 'Q30' (closes D-12); open the R10 DOI; accept or amend `decisions/001_cycle1_decision.md`.
5. **After gates 1-3:** decide on S2 in a new decision note. Then return to the wider path (cooperation → major transitions → intelligence → other planets).

## 7. How to resume in a new chat
Paste this file and `ledger/disagreements.yaml`; say which round it is; paste the other AI's latest reply into `rounds/raw/`; ask for an evaluation in the label format of PROTOCOL.md; ask for ≤ 5 questions on open disagreements. Update this file and the ledgers last.
