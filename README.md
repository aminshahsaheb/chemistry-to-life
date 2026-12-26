# chemistry-to-life

[![tests](https://github.com/aminshahsaheb/chemistry-to-life/actions/workflows/tests.yml/badge.svg)](https://github.com/aminshahsaheb/chemistry-to-life/actions/workflows/tests.yml)
![code: MIT](https://img.shields.io/badge/code-MIT-blue)
![text: CC BY 4.0](https://img.shields.io/badge/text-CC%20BY%204.0-lightgrey)
![status: cycle 2, pre-registration draft](https://img.shields.io/badge/status-cycle%202%20%C2%B7%20pre--registration%20draft-informational)

**An evidence ledger and a set of tested calculations for one question: how can a chemical system turn properties of its parts into properties of a whole, without losing integrity to competition, parasites and mixing?**
The question starts at the origin of life (replicators, compartments, protocells) and is meant to continue through cooperation, major evolutionary transitions, intelligence, civilisation and other planets.

Languages: **English** · [فارسی](i18n/README.fa.md) · [العربية](i18n/README.ar.md) · [中文](i18n/README.zh-CN.md) · [Español](i18n/README.es.md) · [Français](i18n/README.fr.md) · [Русский](i18n/README.ru.md) · [हिन्दी](i18n/README.hi.md)

## What this is, honestly

- A **structured record** of a multi-round written exchange between two AI analysts (Claude and GPT) with a human in the loop. Every claim carries a *type*, a *confidence* and a *source-check level* for each analyst.
- A small set of **tested calculations and toy models**: Eigen error threshold, Poisson loading of vesicles, multilevel Price decomposition, a cooperator–parasite–compartment toy, and an error-model comparison tool for sequencing data.
- **Not** original experimental research, not peer reviewed, and not evidence by consensus. Agreement between two AIs is not verification. Check the cited sources before relying on anything here.

## Start here

| If you want to… | open |
| --- | --- |
| see the current state in one file (either AI can resume from it) | [`PROJECT_STATE.md`](PROJECT_STATE.md) · Persian mirror [`PROJECT_STATE.fa.md`](PROJECT_STATE.fa.md) |
| check a claim, a source or a disagreement | [`ledger/`](ledger) |
| learn the rules and how to update | [`PROTOCOL.md`](PROTOCOL.md), [`CONTRIBUTING.md`](CONTRIBUTING.md) |
| read the exchange itself (Persian) | [`rounds/`](rounds) |
| reproduce a number | [`analysis/`](analysis), then `pytest` |

## Where it stands (2026-12-26)

Cycle 1 (five rounds) is closed. Both analysts agree on [decision note 001](decisions/001_cycle1_decision.md) (accepted by the maintainer on 2026-12-16): **limited continuation**, S2 and S4 not started. Cycle 2 has three gates: the QT45 read-level analysis (gate 2), a membrane-compatibility screen (gate 3), then completion of S0 and S1. The exchange is at round 31.

![D against its refit null on synthetic data, error rates matched](figures/fig1_d_against_null.png)

*Synthetic data only. No real QT45 read has been analysed with the read-level statistics yet.*

**Done with real files** (Zenodo archive of the QT45 paper, inspected in place, never extracted):
- The archive holds 7 processed FASTA files, 3,778,487 reads, with 74-nt references (16-nt left primer, 45-nt window, 13-nt right primer). It has no molecule identifier, no replicate identifier and no base qualities, so molecule-level conclusions cannot be drawn from it.
- The (+) window is derived from the reference files: it reproduces all 14 base identities named in the paper text, and its 13 triplets (7, a hexamer, 6) match the figure reading. An earlier 45-nt sequence built from the figure's block order was wrong in order and was withdrawn ([X-31](ledger/corrections.yaml)). The (−) frame (15 triplets) is read from Fig. 4D and checked against the references.
- The authors' own filter, re-run on the processed files, gave the ratios of perfect to passing reads that were registered beforehand (0.109 and 0.434; measured 0.1088 and 0.4341).

![The QT45 window and the triplet frames](figures/fig3_qt45_windows.png)

**Pre-registration.** [`analysis/results/PREREG.md`](analysis/results/PREREG.md) (v0.14) is a **draft, not frozen**. It fixes the statistics before any real read is analysed. Its null (every draw refits the pooled error rates) was implemented independently by GPT in numpy and C++; on shared matrices the numpy code and this repository's code agree on D to 1e-16 and on the null mean within 0.1 %, and his C++ program was also run at 500,000 reads (his rows, recomputed by Claude from the stored files). The statistic D stays a reported number, not a test. With error rates matched (50,000 reads, nine matrices per setting) the ratio of D to its null is 0.99 and 1.02 for independent errors at 0.02 and 0.05, and 1.08 and 1.17 for a parity-type pattern of the same marginal rates: the ranges overlap at 0.02 and barely separate at 0.05. A first comparison at 500,000 reads (one parity matrix) had unmatched rates and has been withdrawn as evidence of a separation; the ratio does not grow with the number of reads (ledger C-123, C-125, C-127, correction X-50). The freeze (one commit, six preconditions listed in the pre-registration) needs the pipeline scripts `analysis/track_b_*.py` (registration, aligner, read sets and report are written and tested on synthetic data only), a review of them and a second analyst's reproduction. In round 24 the rule for reads with insertions or deletions changed from identical alignments to **alignment classes** (alignments linked by moving gap blocks along identical sequence, merge moves included, are one class; a class is not one molecular event): identical alignments would have discarded about half of all single-base indels on the real references (ledger C-131, C-132, correction X-53); three programs (the reference, a blind re-implementation from the written specification, and GPT's own) agree byte for byte on all 200 test vectors; they read one definition, so this does not show that the definition is right, and the end-to-end review is still open (C-143, C-146, C-148). In round 27 GPT showed that a deletion starting just outside the window but removing window bases was not counted; the rule now tests the overlap, and a second report looks at every optimal alignment and flags reads whose window membership depends on the alignment chosen (C-156, C-157). Both analysts keep merge moves in the main class definition with a required no-merge sensitivity (D-18). In round 28 both analysts closed the open point on reads with insertions or deletions: they are described but enter none of the co-occurrence statistics, because a deleted base can change its column between equally good alignments without leaving the window (C-163, C-165). The first pipeline scripts, which register the input bytes, align each extracted span and put each record into the read sets, are tested on synthetic archives only (`analysis/track_b_00_register.py`, `track_b_01_align.py`, `track_b_02_sets.py`, C-177). In round 29 GPT's program for the boundary report matched the reference byte for byte on 400 vectors that neither side chose (C-170), and his two objections led to fixes: the registration outputs now appear all together or not at all (C-171), and the record codes are no longer presented as a partition of the rejected reads (C-173). In round 30 Claude found that the rule which defines the primary read set leaves out close error pairs: two substitutions can tie with a deletion plus an insertion, so 42 % of the reads with adjacent substitutions were dropped, and independent errors in synthetic reads gave a within-triplet ratio of about 0.7 to 0.8 instead of 1 (C-183). In round 31 the second analyst got the same counts with his own program and proposed keeping the reads whose gapped alignment only ties; his own adversarial generators then showed that this admits 8.5 to 16 % of reads with a compensating deletion and insertion, which raise the same ratio far above 1, while the contrast between the true frame and the shifted ones (E) stayed between 0.69 and 1.15 (C-187 to C-189). No rule that looks at one read at a time can separate the two cases, so no single primary set is named: both are computed and the point stays open ([OPEN-7], C-190). What is still missing before a freeze is listed item by item in [`analysis/results/FREEZE_CHECKLIST.md`](analysis/results/FREEZE_CHECKLIST.md).

**Earlier results** (all with their ledger ids in [`PROJECT_STATE.md`](PROJECT_STATE.md)):
- The QT45 figures 92.6 / 94.1 / 10.9 / 43.4 % come from four different measurements.
- Exact Eigen threshold at 94.1 % per-nt fidelity and 45 nt: σ_min = 15.43. The measured perfect fractions give 1/Q = 9.17 for the (−) step and 2.30 for the (+) step; the error threshold of a complete cycle **cannot be determined with current data**.
- At 8 nM, a 200 nm vesicle is empty with probability 98 %; mean template copies reach 2 only at about 0.93 µm.
- Compositional memory is measurable in droplet systems (Ledoux et al. 2026). In a toy model it shifts the bottleneck size at which cooperators persist; nothing here is a prediction for real RNA.
- Mizuuchi 2022 (droplet evolution) was checked in its Methods: RNA lineages were tracked, droplet lineages were not, so it is not strict compartment-level multilevel selection.
- Open: whether the triplet-clustering hypothesis can be tested at all with read-level data, which observable separates protocell-first from RNA-first views, and whether any membrane tolerates the QT45 conditions together (the analysts found no paper that tested them together; this is not proof of absence).

![Exact Eigen threshold for a 45-nt template](figures/fig4_eigen_threshold.png)

All four figures are regenerated from files in the repository by `python3 -m analysis.make_figures` ([`figures/README.md`](figures/README.md) has the sources and alt text).

## Quick start

```bash
pip install -r requirements.txt
make test                                # or: pytest   (the full test suite)
make ledger                              # consistency check of the evidence ledger
make figures                             # regenerates figures/*.png
python -m analysis.eigen_threshold       # error-threshold numbers
python -m analysis.multilevel_sim        # cooperator/parasite toy sweep
python -m analysis.qt45_error_models     # validation on synthetic reads
```

The real archive is not stored here (`.gitignore`). To inventory it yourself, download `fidelity_zenodo.zip` from the Zenodo record named in [`ledger/sources.yaml`](ledger/sources.yaml) and run `python3 -I analysis/stage_a_inventory.py PATH_TO_ZIP --count`; the script reads the zip in place and does not extract or execute anything.

## Layout

```
PROJECT_STATE.md / .fa.md   master state (English canonical, Persian mirror)
PROTOCOL.md                 evidence labels and round rules
CONTRIBUTING.md             how to propose a claim, a source check or a correction
CITATION.cff                how to cite this repository
ledger/                     claims, sources, disagreements, corrections (YAML) + SCHEMA.md
decisions/                  decision notes (001: end of cycle 1)
rounds/                     round messages (Persian); rounds/raw/ holds the AI replies and result files unchanged
analysis/                   tested code and results (see analysis/README.md); analysis/results/ holds PREREG.md
figures/                    four figures regenerated from the ledger and result files (figures/README.md)
docs/                       exported Persian supplementary document (revision 14)
tests/                      pytest (also run by the GitHub Actions workflow)
i18n/                       short READMEs in other languages
.github/                    issue and pull-request templates, CI workflow
```

## How to cite

See [`CITATION.cff`](CITATION.cff) (GitHub shows a "Cite this repository" button). A plain-text form:

> aminshahsaheb (maintainer), with Claude (Anthropic) and GPT (OpenAI) as analysts. *chemistry-to-life: an evidence ledger and tested calculations from the origin of life to cooperation.* 2026. https://github.com/aminshahsaheb/chemistry-to-life

Cite the original papers for any scientific claim, not this repository.

## Contributing

Open an issue with a claim, a source and the level at which you checked it, or a correction. Corrections are logged, not erased. See [`CONTRIBUTING.md`](CONTRIBUTING.md).

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Text and ledgers: CC BY 4.0 ([`CONTENT_LICENSE.md`](CONTENT_LICENSE.md)). Scientific claims should cite the original papers, not this repository.
