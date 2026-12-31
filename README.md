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
| see what has been computed, and on which data | [`RESULTS.md`](RESULTS.md) |
| check a claim, a source or a disagreement | [`ledger/`](ledger) |
| learn the rules and how to update | [`PROTOCOL.md`](PROTOCOL.md), [`CONTRIBUTING.md`](CONTRIBUTING.md) |
| read the exchange itself (Persian) | [`rounds/`](rounds) |
| reproduce a number | [`analysis/`](analysis), then `pytest` |

## Where it stands (2027-01-01)

Cycle 1 (five rounds) is closed. Both analysts agree on [decision note 001](decisions/001_cycle1_decision.md) (accepted by the maintainer on 2026-12-16): **limited continuation**, S2 and S4 not started. Cycle 2 has three gates: the QT45 read-level analysis (gate 2), a membrane-compatibility screen (gate 3), then completion of S0 and S1. The exchange is at round 37. On 2027-01-01 the maintainer chose [decision note 002](decisions/002_cycle2_decision.md): gate 2 is finished on a closed list by round 39, or stopped.

![D against its refit null on synthetic data, error rates matched](figures/fig1_d_against_null.png)

*Synthetic data only. No real QT45 read has been analysed with the read-level statistics yet.*

**Done with real files** (Zenodo archive of the QT45 paper, inspected in place, never extracted):
- The archive holds 7 processed FASTA files, 3,778,487 reads, with 74-nt references (16-nt left primer, 45-nt window, 13-nt right primer). It has no molecule identifier, no replicate identifier and no base qualities, so molecule-level conclusions cannot be drawn from it.
- The (+) window is derived from the reference files: it reproduces all 14 base identities named in the paper text, and its 13 triplets (7, a hexamer, 6) match the figure reading. An earlier 45-nt sequence built from the figure's block order was wrong in order and was withdrawn ([X-31](ledger/corrections.yaml)). The (−) frame (15 triplets) is read from Fig. 4D and checked against the references.
- The authors' own filter, re-run on the processed files, gave the ratios of perfect to passing reads that were registered beforehand (0.109 and 0.434; measured 0.1088 and 0.4341).

![The QT45 window and the triplet frames](figures/fig3_qt45_windows.png)

**Pre-registration.** [`analysis/results/PREREG.md`](analysis/results/PREREG.md) (v0.17) is a **draft, not frozen**. It fixes the statistics before any real read is analysed, and the second analyst does not agree to a freeze yet. What has been computed, and on which data, is listed in [`RESULTS.md`](RESULTS.md); what is missing before a freeze in [`analysis/results/FREEZE_CHECKLIST.md`](analysis/results/FREEZE_CHECKLIST.md). The open points that matter most, all found on synthetic reads:

- **Which reads enter the error matrix.** The strict rule leaves out close pairs of real substitutions; keeping ties lets in compensating deletions and insertions. No rule that looks at one read at a time separates the two, so both sets are computed; when their results count as different is not yet defined in numbers ([OPEN-7]; C-183, C-187 to C-190, D-20).
- **A limit of the method.** A compensating deletion and insertion can give the same 74-nt read as two substitutions. Both analysts therefore read every pattern as a statistical pattern of the reads, not as a statement about molecular events (C-194 to C-196, C-202).
- **No calibrated test of a frame contrast yet.** The ratio E takes no part in a decision any more; the difference R0 - max(R1, R2) is the candidate. The calibration proposed for it has been revised once and still cannot be adopted: it is off-centre in the strict set, its error rates lie below those of most files and it costs too much ([OPEN-8]; C-197, C-204, C-206 to C-213). Round 35 proposes a test conditional on the margins of the selected reads, which needs no estimated error rate and holds its size on independent substitutions; the second analyst has written an independent program for it, and the decision rule is still open (C-215 to C-227).
- **The frame contrast is not specific to the triplet register.** Errors that are merely next to each other, together with unequal position rates, can move it in the direction of the claim; no control for this has been found (C-232, C-233), so the sentence a positive file may carry claims nothing specific to triplets (C-240).
- **An argument this gate started from is withdrawn as it stood.** 10.9 % error-free products against 6.5 % does not rule out independent errors (C-07, withdrawn; C-231).
- **Copies of one molecule.** The processed files carry no molecule identifier. When synthetic molecules are read more than once, both candidate nulls reject about 13 % at a nominal 5 %, so a result can only be a statement about reads (C-217).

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
RESULTS.md                  what has been computed, on real or synthetic data, and what has not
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
