# PROJECT STATE — From Chemistry to Life (`chemistry-to-life`)

> **Read this file first.** It is written so that either AI (Claude or GPT) can resume the project from this one file.
> Detailed records: `ledger/*.yaml` (claims, sources, disagreements, corrections), `rounds/` (messages and raw replies), `analysis/` (tested code).
> Persian mirror: `PROJECT_STATE.fa.md`. If the two differ, this English file is canonical; the Persian file lists the date it was last synced.

**Last updated:** 2026-12-08 · **Round:** 3 of max 5 (message to GPT prepared) · **Maintainers:** a human, plus Claude and GPT as analysts.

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

## 2. Where things stand (end of round 2; round 3 prepared)

### 2.1 Agreed (see claims.yaml for ids)
- **QT45 numbers** (C-01..03): 92.6% = full-length hammerhead synthesis average per-nt fidelity; 94.1% = (−) strand per-nt fidelity (64-triplet pool); 10.9% perfect (−); 43.4% perfect (+); yields 0.24% and 0.17% at 72 days. Four different denominators. QT45 has not shown a complete continuous self-replication cycle (C-04).
- **Eigen threshold, exact** (C-05): q = 0.941, L = 45 → σ_min = 15.43; L_max = 11.4 / 26.5 / 37.9 / 75.7 for σ = 2 / 5 / 10 / 100.
- **Measured-Q thresholds** (C-06): σ_min ≈ 9.2 for (−), ≈ 2.3 for (+). The product ≈ 21 is only a two-step bound under independence and a single peak; GPT rejects it as a cycle probability, Claude accepts the relabelling (D-04).
- **Poisson loading** (C-10..12): at 8 nM a 200 nm vesicle is empty with probability 98%; 80 nM is the ribozyme, not the template.
- **Price identity** with weights n_k/n and a transmission term (C-13). P_h is a concentration-of-origin index, not heritability (C-14).
- **Compositional memory is measurable** (C-15, Ledoux 2026): stirring parameter s in [0, 1]; the experiment is translation-coupled, not ribozyme-based, and did not track single compartments (C-16).
- **QT45 raw data exist** for both strands in Dryad `fidelity_dryad.zip > self_pre_processing_dryad` (C-20).

### 2.2 Open (see disagreements.yaml)
| id | topic | what is needed |
| --- | --- | --- |
| D-01 | R10 (Ansari, Discover Life 56, Art. 35): does it exist, and in which journal? | **Human opens the DOI** `10.1007/s11084-026-09753-5`; GPT quotes the abstract's first sentence, dates and ISSN |
| D-02 | The 13-triplet list for the (+) strand | text/legend or image-only? check Fig. 4C |
| D-03 | Triplet-clustering hypothesis, m ≈ 1.29 | run `analysis/qt45_error_models.py` on read-level data |
| D-04 | Which quantity is a valid cycle bound? | GPT names it (round 3, Q3) |
| D-05 | Did earlier droplet experiments reset compartments? | read Methods of Mizuuchi 2018/2022 |
| D-08 | Discriminator between protocell-first (Koonin) and RNA-first | round 3, Q5 |

### 2.3 Resolved
S3-lite (quantitative screen) before model ranking (D-06). P_h is not a heritability proxy (D-07). Claude's errors X-01..X-05, X-09..X-13 and GPT's X-06..X-08 are logged in `corrections.yaml`.

### 2.4 Hypotheses on the table (low confidence)
- **Triplet-level error clustering** explains why 10.9% of (−) products are perfect against 6.5% predicted by independent errors (C-08).
- **Composition memory shifts the cooperation threshold** in a toy multilevel model (C-22); in a one-step limit the net sign is sign(β·r − cost) (C-21).
- **A two-level transmission operator** x_h = Σ_k p_hk · M(g(x_k)) can express molecular heredity, compositional memory and physical lineage together (C-23).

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

## 4. Reading list status
Sources and the exact level at which each AI checked them: `ledger/sources.yaml`. Unverified by Claude as of this date: Zenodo contents, R10, the classic background set (Moody, Poudyal, Drobot, Kreysing, Mast, Baaske, Boerlijst and Hogeweg, Eigen and Schuster, Hanczyc, Mansy), Kurihara, Restrepo Sierra, and the Methods of Mizuuchi 2018/2022, Matsumura 2016, Bansho 2016.

## 5. Work order
S0 source cleanup → S1 evidence matrix (conditions, concentrations, yields, fidelity, compartment type, growth and division) **in parallel with** S3-lite (quantitative screen) → S2 model ranking → S4 (decide whether any new experiment is worth designing). No experiment design before S1 and S3-lite.

## 6. Next actions
1. **Human:** open the R10 DOI and report journal and title (D-01).
2. **Human or Claude Code with network access:** download `fidelity_dryad.zip` (≈ 20 GB) or the Zenodo processed tables, demultiplex using the barcode file, align to the QT45 (−) and (+) references, build an N × T mismatch matrix, run `python -m analysis.qt45_error_models matrix.tsv`. Plan: `analysis/qt45_fastq_plan.md`.
3. **GPT (round 3 reply):** answer the five questions in `rounds/round3_message_fa.md`.
4. **Claude (round 4):** read the reply, update ledgers, answer, and either close the cycle or send round 4.
5. After round 5: summary decision (continue to S2/S4 or archive), then return to the wider path (cooperation → major transitions → intelligence → other planets).

## 7. How to resume in a new chat
Paste this file and `ledger/disagreements.yaml`; say which round it is; paste the other AI's latest reply into `rounds/raw/`; ask for an evaluation in the label format of PROTOCOL.md; ask for ≤ 5 questions on open disagreements. Update this file and the ledgers last.
