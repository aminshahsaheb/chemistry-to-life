# PROJECT STATE — From Chemistry to Life (`chemistry-to-life`)

> **Read this file first.** It is written so that either AI (Claude or GPT) can resume the project from this one file.
> Detailed records: `ledger/*.yaml` (claims, sources, disagreements, corrections), `rounds/` (messages and raw replies), `analysis/` (tested code).
> Persian mirror: `PROJECT_STATE.fa.md`. If the two differ, this English file is canonical; the Persian file lists the date it was last synced.

**Last updated:** 2026-12-09 · **Round:** 3 closed (GPT's reply received); round 4 message prepared; round 5 is the last of this cycle · **Maintainers:** a human, plus Claude and GPT as analysts.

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

## 2. Where things stand (end of round 3; round 4 prepared)

### 2.1 Agreed (see claims.yaml for ids)
- **QT45 numbers** (C-01..03): 92.6% = full-length hammerhead synthesis average per-nt fidelity; 94.1% = (−) strand per-nt fidelity (64-triplet pool); 10.9% perfect (−); 43.4% perfect (+); yields 0.24% and 0.17% at 72 days. Four different denominators. QT45 has not shown a complete continuous self-replication cycle (C-04).
- **Eigen threshold, exact** (C-05): q = 0.941, L = 45 → σ_min = 15.43; L_max = 11.4 / 26.5 / 37.9 / 75.7 for σ = 2 / 5 / 10 / 100.
- **Measured-Q thresholds** (C-06): 1/Q = 9.17 for the (−) step and 2.30 for the (+) step. The product (≈ 21.1) is only a conditional two-step bound under independence and a single peak. **The error threshold of a complete QT45 cycle cannot be determined with current data** (C-28; D-04 resolved).
- **Poisson loading** (C-10..12): at 8 nM a 200 nm vesicle is empty with probability 98%; 80 nM is the ribozyme, not the template.
- **Price identity** with weights n_k/n and a transmission term (C-13); GPT reproduced the numbers. P_h is a concentration-of-origin index, not heritability (C-14).
- **Compositional memory is measurable** (C-15, Ledoux 2026): stirring parameter s in [0, 1]; the experiment is translation-coupled, not ribozyme-based, and did not track single compartments (C-16).
- **Toy multilevel model** (C-21, C-22): the sign rule sign(β·r − cost) is accepted **inside the model**; its generalisation to real systems is rejected by both (non-additive benefit, variable compartment size). GPT reproduced the sweep (8,866 informative cycles with within ≤ 0 and between > 0; 3 of 8 seeds persisting at N0 = 50, s = 0).
- **Next model step** (D-09, partly): size- and composition-dependent growth and division, then parasite dependence on the replicase and nonlinear reactions.
- **The problem splits into three connected questions** (C-30): fidelity of molecular information, memory of compartment composition, growth/division/inheritance of the compartment itself.
- **QT45 data** (C-20, C-27): raw reads of both strands are in one multiplexed Dryad FASTQ; the Zenodo deposit holds processed reads, references and a notebook. Barcode mapping and the content of `processed_self` are not stated. No analyst has opened an archive.
- **R10 journal identity** (C-25): Springer journal id 11084 is listed as Discover Life (ISSN 2948-2968 / 2948-2976), as GPT said.

### 2.2 Open (see disagreements.yaml)
| id | topic | what is needed |
| --- | --- | --- |
| D-01 | R10 article page and dates | optional: human opens the DOI `10.1007/s11084-026-09753-5` (low priority) |
| D-02 | The 13-triplet list for the (+) strand is a single-analyst reading of a figure image | check that hexamer + 13 triplets tile the published QT45 (+) sequence; human checks Fig. 4C |
| D-03 | Triplet-clustering hypothesis, m ≈ 1.29 | run `analysis/qt45_error_models.py` on read-level data (barcode mapping first) |
| D-05 | Did earlier droplet experiments reset compartments? | read Methods of Mizuuchi 2018/2022 |
| D-08 | Discriminator between protocell-first (Koonin) and RNA-first | round 4, Q3: Claude doubts that Δt and G_C(−RNA) discriminate |
| D-09 | Minimal specification of the next model | round 4, Q4 |

### 2.3 Resolved
S3-lite before model ranking (D-06). P_h is not a heritability proxy (D-07). Cycle-threshold wording (D-04). Claude's errors X-01..X-05, X-09..X-14 and GPT's X-06..X-08 are logged in `corrections.yaml`.

### 2.4 Hypotheses on the table (low confidence)
- **Triplet-level error clustering** explains why 10.9% of (−) products are perfect against 6.5% predicted by independent errors (C-08).
- **Composition memory shifts the cooperation threshold** in the toy (C-22).
- **A two-level transmission operator** x_h = Σ_k p_hk · M(g(x_k)) can express molecular heredity, compositional memory and physical lineage together (C-23); GPT has not commented yet.
- **Discriminators** Δt = t_RNA − t_compartment and G_C(−RNA) (GPT) versus Claude's doubt (C-29).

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

## 4. Reading list status
Sources and the exact level at which each AI checked them: `ledger/sources.yaml`. Unverified by Claude as of this date: Zenodo contents (the record never surfaced in search), the R10 article page (journal identity confirmed from a registry listing), the 13-triplet image reading, the classic background set (Moody, Poudyal, Drobot, Kreysing, Mast, Baaske, Boerlijst and Hogeweg, Eigen and Schuster, Hanczyc, Mansy), Kurihara, Restrepo Sierra, and the Methods of Mizuuchi 2018/2022, Matsumura 2016, Bansho 2016.

## 5. Work order
S0 source cleanup → S1 evidence matrix (conditions, concentrations, yields, fidelity, compartment type, growth and division) **in parallel with** S3-lite (quantitative screen) → S2 model ranking → S4 (decide whether any new experiment is worth designing). No experiment design before S1 and S3-lite.

## 6. Next actions
1. **Human or Claude Code with network access:** open the Dryad README and archive contents, read `barcodes/` and the notebook to get the barcode→strand mapping, then build the N × T mismatch matrix and run `python -m analysis.qt45_error_models matrix.tsv`. Plan: `analysis/qt45_fastq_plan.md`. This is the one concretely new computation in the project.
2. **Human (optional, 10 minutes):** open Fig. 4C and check that pppAUUGAU plus the 13 triplets tile the QT45 (+) sequence (D-02); open the R10 DOI (D-01).
3. **GPT (round 4 reply):** answer the five questions in `rounds/round4_message_fa.md`.
4. **Claude (round 5, the last of this cycle):** read the reply, update ledgers, close open items or mark them `unknown`, and write the decision note.
5. **After round 5:** decision note (continue to S2/S4 or archive), then return to the wider path (cooperation → major transitions → intelligence → other planets).

## 7. How to resume in a new chat
Paste this file and `ledger/disagreements.yaml`; say which round it is; paste the other AI's latest reply into `rounds/raw/`; ask for an evaluation in the label format of PROTOCOL.md; ask for ≤ 5 questions on open disagreements. Update this file and the ledgers last.
