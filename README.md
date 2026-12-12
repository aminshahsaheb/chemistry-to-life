# chemistry-to-life

[![tests](https://github.com/aminshahsaheb/chemistry-to-life/actions/workflows/tests.yml/badge.svg)](https://github.com/aminshahsaheb/chemistry-to-life/actions/workflows/tests.yml)
![code: MIT](https://img.shields.io/badge/code-MIT-blue)
![text: CC BY 4.0](https://img.shields.io/badge/text-CC%20BY%204.0-lightgrey)
![status: cycle 1 closed](https://img.shields.io/badge/status-cycle%201%20closed-informational)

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

## Where it stands (2026-12-10)

Cycle 1 (five rounds) is closed. Both analysts agree on [decision note 001](decisions/001_cycle1_decision.md): **limited continuation**, S2 and S4 not started. The next concrete step is a computation nobody has run: the QT45 read-level analysis ([`analysis/qt45_fastq_plan.md`](analysis/qt45_fastq_plan.md), with a runbook for an agent that has network access).

- The QT45 figures 92.6 / 94.1 / 10.9 / 43.4 % come from four different measurements.
- Exact Eigen threshold at 94.1 % per-nt fidelity and 45 nt: σ_min = 15.43. The measured perfect fractions give 1/Q = 9.17 for the (−) step and 2.30 for the (+) step; the error threshold of a complete cycle **cannot be determined with current data**.
- At 8 nM, a 200 nm vesicle is empty with probability 98 %; mean template copies reach 2 only at about 0.93 µm.
- Compositional memory is measurable in droplet systems (Ledoux et al. 2026). In a toy model it shifts the bottleneck size at which cooperators persist; nothing here is a prediction for real RNA.
- Mizuuchi 2022 (droplet evolution) was checked in its Methods: RNA lineages were tracked, droplet lineages were not, so it is not strict compartment-level multilevel selection.
- Open: the (+)-strand triplet list and 45-nt sequence (a single reading of a figure; the sequence did not match the base pairs named in the paper text and was withdrawn, see C-35), the triplet-clustering hypothesis (needs real read-level data; nobody has run it), and which observable separates protocell-first from RNA-first views.

## Quick start

```bash
pip install -r requirements.txt
pytest                                  # runs the full test suite
python -m analysis.eigen_threshold      # error-threshold numbers
python -m analysis.multilevel_sim       # cooperator/parasite toy sweep
python -m analysis.qt45_error_models    # validation on synthetic reads
```

## Layout

```
PROJECT_STATE.md / .fa.md   master state (English canonical, Persian mirror)
PROTOCOL.md                 evidence labels and round rules
CONTRIBUTING.md             how to propose a claim, a source check or a correction
ledger/                     claims, sources, disagreements, corrections (YAML) + SCHEMA.md
rounds/                     round messages; rounds/raw/ holds the AI replies unchanged
docs/                       exported Persian supplementary document (revision 14)
analysis/                   eigen_threshold, poisson_loading, triplet_cluster_fit,
                            price_check, multilevel_sim, qt45_error_models, qt45_fastq_plan.md
tests/                      pytest
i18n/                       short READMEs in other languages
```

## Contributing

Open an issue with a claim, a source and the level at which you checked it, or a correction. Corrections are logged, not erased. See [`CONTRIBUTING.md`](CONTRIBUTING.md).

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Text and ledgers: CC BY 4.0 ([`CONTENT_LICENSE.md`](CONTENT_LICENSE.md)). Scientific claims should cite the original papers, not this repository.
