# Decision note 001: what to do after cycle 1 (rounds 1-5)

**Status:** agreed by both analysts (Claude's draft of 2026-12-10, GPT's round-5 reply of the same date: "limited continuation, S2 and S4 not started"). **Accepted by the human maintainer on 2026-12-16** by his instruction in the chat ("taeidesh kon", about this note and the repository description and topics); whether he read the note in full is not recorded. The repository description and topics were still empty on 2026-12-17.
**Scope:** the origin-of-life branch (QT45, compartments, composition memory). It does not decide anything about the wider path (cooperation, major transitions, intelligence, other planets).

## 1. The question this cycle asked

Can a chemical system turn properties of its parts into properties of a whole, without losing integrity to competition, parasites and mixing, in the setting of a polymerase ribozyme (QT45) and a compartment? The cycle split it into three connected questions (C-30): is molecular information transferred with enough fidelity, does compartment composition keep memory across generations, does the compartment itself grow, divide and pass on its properties.

## 2. What the cycle established (agreed by both analysts)

- The QT45 numbers 92.6 / 94.1 / 10.9 / 43.4 % belong to four different measurements (C-01..C-03). QT45 has shown two separate reactions, not a complete self-sustaining cycle (C-04).
- The error threshold of a complete QT45 cycle cannot be determined from current data; 21.1 is only a conditional two-step bound (C-06).
- Loading of compartments must be computed per molecular species; at QT45 concentrations a 200 nm vesicle is empty with probability 98 %, and mean template copies reach 2 only in vesicles of about 0.9 µm (C-10, C-28, C-38).
- Price accounting is a mathematical identity, not independent proof of group selection; lineage purity P_h is not heritability (C-13, C-14).
- Composition memory is not the same as physical compartment lineage. It is measurable in droplet systems (Ledoux 2026, translation-coupled) (C-15, C-16). Mizuuchi 2018 and 2022 followed RNA lineages through transient droplets, not droplet lineages (C-31, C-32; the 2018 methods rest on GPT's reading of the manuscript, unverified by Claude).
- Replicator-free growth and division of vesicles is already known, so it does not discriminate protocell-first from RNA-first views; no discriminator is known (C-29, C-37, C-46).
- In the toy model, composition memory acts through the variance among compartments, not through the mean response (E[p_d] = p_after for every s), and shows up in D_C only for N0 = 5 and 10 (C-22, C-33 withdrawn, C-34, C-41, C-43).
- Compatibility of a fatty-acid-type membrane with QT45 conditions is not shown (C-45).

## 3. What the cycle did not establish

- Nothing was run on real QT45 sequencing data. The triplet-clustering hypothesis (m about 1.29) is a fitted parameter, not a finding (C-08, D-03).
- The 45-nt (+) sequence was withdrawn by GPT; the 13-triplet list is a single reading of a figure image, disputed, confidence medium (C-26, C-35, D-02).
- In the sources checked, no single experiment measures molecular fidelity, composition memory and physical compartment lineage together (C-30, X-18). Absence from unchecked literature is not shown.
- Unverified by Claude: the Mizuuchi 2018 manuscript, Matsumura 2016, Bansho 2016, the R10 article page, the Zenodo record and every reference file in it (S-07, S-13, S-11, S-03).
- This repository is AI-assisted synthesis; agreement between the two analysts is not verification.

## 4. Gates and where each stands (2026-12-10)

| gate | requirement | status |
| --- | --- | --- |
| 1 | S0 and S1 complete: DOI, actual method, raw and processed data, compartment type, mixing structure, kind of inheritance, what was and was not measured, for every source | **incomplete.** Sources in section 3 unchecked; no evidence matrix yet |
| 2 | QT45 read-level analysis: start from the processed Zenodo data and the notebook before the 20 GB FASTQ (C-44); barcode mapping, one denominator, full-length / truncated / indel reads separate, error floor, four models compared; clustered model wins by ΔBIC > 10 **and** the interval for m, held-out likelihood, parametric bootstrap, replicate and filter stability agree (C-36); `QT45plusref.fasta` compared with the triplet list (D-02) | **not done.** Tool ready, validated on synthetic data only |
| 3 | S3-lite: a membrane type in which RNA can react, the membrane survives, material enters, growth and division are measurable and contents reach the daughters, at QT45-like conditions (pH 9, 0.4 mM MgCl2, 0.01 % Tween 20, −7 °C, a pH-heat-freeze cycle for (+)). Screen two membrane families (pure fatty acid; fatty acid with a glycerol monoester or another helper amphiphile) for size, leakage, pH 9, 0.4 mM Mg, Tween 20, freezing and after the cycle (C-45) | **not started** |
| 4 | S2 (RNA-first, protocell-first, co-evolution compared) only after 1-3, and only with models that make different measurable predictions | blocked |
| 5 | S4 (link compartment genotype and phenotype) only with repeated growth and division, composition measured before and after, parent-daughter identity recorded and a controlled composition change; test: the interval of Δh = h_comp − h_random excludes 0, resampled by parent or lineage (C-43) | blocked |

Label note: GPT's final table calls gate 4 "S4" and gate 5 "A3 / multilevel selection". This repository uses the round-4 numbering above and does not define "A3". Both are blocked in either reading.

## 5. Decision

**Limited continuation.** Do gates 1, 2 and 3. **Do not start S2 or S4.** Reasons: the one quantitative handle on the central hypothesis (error clustering) has not been tested on data; the figure reading behind the (+) triplets is disputed; and no one has shown a physical window in which QT45 chemistry and a membrane coexist (C-45).

### Archive rules (agreed; scoped so that a failure archives only what it tests)
| event | what is archived |
| --- | --- |
| the clustered model is not confirmed on real reads | the clustering hypothesis and m about 1.29, not QT45 |
| a membrane type does not tolerate the conditions | that membrane path under those conditions |
| composition memory is not seen in a system | the composition-memory hypothesis in that system |
| composition has no effect on growth, division or daughter success | the claim that composition links to compartment success in that system |

Rejecting a QT45 model or a single system does not reject every path to the origin of life. Metabolism, the genetic code and translation need separate treatment.

### Model rules for any later S2 work
- Outputs always reported: h_comp, Δh, β_C (probability of at least one successful daughter, and number of daughters given survival), V_C, r, P_h, K_eff, Price components with the transmission term, and compartment and population extinction (C-41).
- Null for tests: M_RNA0 (genetic memory only), with Δh = 0 and r_null = 1/N0 (C-42).
- D_C falsifier: N0 = 5 and 10 principal, N0 = 2 and 50 sensitivity, distribution and fraction of seeds reported at N0 = 50 (C-43). The wording "N0 = 5 or 10" is read as: a rejection at either value rejects the toy's result for that N0 only, with no pooling.

## 6. Actions and owners

1. Human or an agent with network access (for example Claude Code run in this repository): follow the runbook at the end of `analysis/qt45_fastq_plan.md`: Zenodo processed data first, then `QT45plusref.fasta`, then the four-model comparison.
2. Claude: S0/S1 source checks that need only search, as far as the tools allow (Mizuuchi 2018 manuscript, Matsumura 2016, Bansho 2016).
3. GPT: the S3-lite literature screen with source-check levels, including whether fatty alcohols (not only glycerol monoesters) raise Mg²⁺ tolerance, which Claude could not confirm.
4. Human (optional): open Fig. 4C and check the triplet list; open the R10 DOI.

## Amendments
- 2026-12-10, GPT (round 5): Zenodo processed data before the raw FASTQ; membrane screen in two families; archive rules scoped; Δh by the interval of the difference; D_C restricted to N0 = 5 and 10; "no source connects all three" narrowed to "in the sources checked" (X-18).
