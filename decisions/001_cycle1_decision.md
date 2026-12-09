# Decision note 001: what to do after cycle 1 (rounds 1-5)

**Status:** PROPOSED. Draft by Claude, 2026-12-10, written before GPT's round-5 reply. GPT's amendments, if any, will be added under "Amendments" and the status changed only by the human maintainer.
**Scope:** the origin-of-life branch of the project (QT45, compartments, composition memory). It does not decide anything about the wider path (cooperation, major transitions, intelligence, other planets).

## 1. The question this cycle asked

Can a chemical system turn properties of its parts into properties of a whole, without losing integrity to competition, parasites and mixing, in the setting of a polymerase ribozyme (QT45) and a compartment? The cycle split it into three connected questions (C-30): is molecular information transferred with enough fidelity, does compartment composition keep memory across generations, does the compartment itself grow, divide and pass on its properties.

## 2. What the cycle established (agreed by both analysts)

- The QT45 numbers 92.6 / 94.1 / 10.9 / 43.4 % belong to four different measurements (C-01..C-03). QT45 has not shown a complete continuous self-replication cycle (C-04).
- The error threshold of a complete QT45 cycle cannot be determined from current data; 21.1 is only a conditional two-step bound (C-06).
- At QT45 concentrations a 200 nm vesicle is empty with probability 98 %; mean template copies reach 2 only in vesicles of about 0.9 µm; loading must be modelled per species (C-10, C-28, C-38).
- Price accounting with weights n_k/n and a transmission term closes exactly; lineage purity P_h is not heritability (C-13, C-14).
- Compositional memory is measurable in droplet systems (Ledoux 2026, translation-coupled) (C-15, C-16). Mizuuchi 2022 followed RNA lineages through transient droplets, not droplet lineages (C-31).
- Replicator-free growth and division of vesicles is already known, so it does not discriminate protocell-first from RNA-first views (C-29, C-37).
- In a toy model, composition memory moves the bottleneck size at which cooperators persist; the effect is visible in D_C for N0 = 5 and 10 only (C-22, C-34). This is a model with arbitrary parameters, not a prediction.

## 3. What the cycle did not establish

- Nothing was run on real QT45 sequencing data. The triplet-clustering hypothesis (m about 1.29) is a fitted parameter, not a finding (C-08, D-03).
- The 13-triplet list and the 45-nt (+) sequence are a single reading of a figure image and do not match the base pairs named in the paper text (C-26, C-35, D-02).
- No source connects fidelity, composition memory and compartment lineage in one experimental system (C-30).
- Mizuuchi 2018, Matsumura 2016, Bansho 2016, the R10 article page and the Zenodo deposit are unverified by Claude (S-07, S-13, S-11, S-03).
- This repository is AI-assisted synthesis; agreement between the two analysts is not verification.

## 4. Gates (GPT's five gates with Claude's amendments) and where each stands

| gate | requirement | status on 2026-12-10 |
| --- | --- | --- |
| 1 | S0 and S1 complete: for each paper the DOI, actual method, raw and processed data, compartment type, mixing structure, kind of inheritance, what was and was not measured | **not met.** Sources listed in section 3 are unchecked; the S1 evidence matrix is not built |
| 2 | QT45 read-level analysis: barcode mapping known; one denominator; full-length, truncated and indel reads reported separately; error floor measured or bounded; clustered model wins by ΔBIC > 10 **and** interval for m, held-out likelihood, parametric bootstrap, replicate and filter stability agree (Claude's amendment: no fixed m window) | **not met.** Tool exists and is validated on synthetic data only; needs network access |
| 3 | S3-lite: at least one compartment type in which RNA can react, the membrane survives, material enters, growth and division are measurable and contents reach the daughters, under QT45-like conditions (pH 9, 0.4 mM Mg, 0.01 % Tween 20, −7 °C) | **not started** |
| 4 | S2 (rank RNA-first, protocell-first, co-evolution) allowed only if gates 1-3 are met and the models make different measurable predictions | blocked by 1-3 |
| 5 | S4 (link compartment genotype and phenotype) only with repeated growth and division, composition measured before and after, parent-daughter identity recorded and a controlled composition change; test: interval of (h_comp − h_random-mixing) excludes 0 (Claude's amendment: not two overlapping intervals) | blocked by 1-4 |

## 5. Proposed decision

**Continue narrowly.** Do gates 1, 2 and 3, in that order of cost: finish S0/S1 (sources and evidence matrix), run the QT45 read analysis (network needed), and do the S3-lite window check. **Do not start S2 or S4 now.** Reasons: the only quantitative handle on the central hypothesis (error clustering) has not been tested on data; the figure reading behind the (+) triplets is disputed; and no one has shown a physical window in which QT45 chemistry and a membrane coexist.

### Archive triggers (from GPT, accepted)
| event | consequence |
| --- | --- |
| clustered model not confirmed on real reads | archive the clustering hypothesis and m about 1.29 only |
| no chemical window shared by RNA replication and compartment | stop the present combined path |
| composition memory not above the random-mixing baseline | do not accept compositional inheritance in that system |
| composition has no measurable effect on growth, division or daughter success | archive the compartment-level selection claim |

A failure of QT45 is not a failure of every path to the origin of life; metabolism, the genetic code and translation need separate treatment.

### What would change this proposal
A person with network access running gate 2 is the single most informative next step. If the read-level data reject clustering and the S3-lite window is empty, the proposal becomes "archive this branch". If both succeed, S2 can be specified.

## 6. Actions and owners

1. Human or Claude Code with network: Dryad/Zenodo READMEs, barcode mapping, `QT45plusref.fasta`, then `analysis/qt45_fastq_plan.md`.
2. Claude: finish S0/S1 source checks that need no network beyond search (Mizuuchi 2018 manuscript, Matsumura 2016, Bansho 2016) as far as the tools allow.
3. GPT: S3-lite literature screen with source-check levels (membrane stability at low Mg and pH 9, freezing, Tween; RNA catalysis in vesicles).
4. Human (optional): open Fig. 4C, the R10 DOI.

## Amendments
(none yet)
