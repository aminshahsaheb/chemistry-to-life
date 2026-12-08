# chemistry-to-life

**An evidence ledger and a set of tested calculations for one question: how can a chemical system turn properties of its parts into properties of a whole, without losing integrity to competition, parasites and mixing?**
The question starts at the origin of life (replicators, compartments, protocells) and is meant to continue through cooperation, major evolutionary transitions, intelligence, civilisation and other planets.

Languages: **English** · [فارسی](i18n/README.fa.md) · [العربية](i18n/README.ar.md) · [中文](i18n/README.zh-CN.md) · [Español](i18n/README.es.md) · [Français](i18n/README.fr.md) · [Русский](i18n/README.ru.md) · [हिन्दी](i18n/README.hi.md)

## What this is, honestly
- A **structured record** of a multi-round written exchange between two AI analysts (Claude and GPT) with a human in the loop, where each claim carries a type, a confidence and a source-check level.
- A small set of **tested calculations and toy models** (error threshold, Poisson loading, Price decomposition, a cooperator–parasite–compartment toy, an error-model comparison tool for sequencing data).
- **Not** original experimental research, not peer reviewed, and not evidence by consensus. Agreement between two AIs is not verification. Check the cited sources before relying on anything here.

## Start here
1. [`PROJECT_STATE.md`](PROJECT_STATE.md) — one file with the current state (Persian mirror: [`PROJECT_STATE.fa.md`](PROJECT_STATE.fa.md)). Either AI can resume from this file alone.
2. [`ledger/`](ledger) — `claims.yaml`, `sources.yaml`, `disagreements.yaml`, `corrections.yaml` (schema in `ledger/SCHEMA.md`).
3. [`PROTOCOL.md`](PROTOCOL.md) — evidence labels, how a round works, how to update.
4. [`rounds/`](rounds) — the messages and the raw replies (in Persian, the language of the exchange).
5. [`analysis/`](analysis) — code; `pytest` runs the tests.

## Current status (2026-12-08)
Round 3 of a maximum of 5 is prepared. Key results so far: the QT45 figures come from four different measurements; the exact Eigen threshold for 94.1% per-nt fidelity at 45 nt is σ_min = 15.43; the measured perfect fractions give σ_min ≈ 9.2 (−) and ≈ 2.3 (+); Poisson loading makes 200 nm vesicles almost always empty at 8 nM; compositional memory is measurable in droplet systems (Ledoux et al. 2026). Open: one citation (R10), the (+)-strand triplet list, the triplet-clustering hypothesis (needs real read-level data), and which observable separates protocell-first from RNA-first views.

## Quick start
```bash
pip install -r requirements.txt
pytest                                  # 13 tests
python -m analysis.eigen_threshold      # error-threshold numbers
python -m analysis.multilevel_sim       # cooperator/parasite toy sweep
python -m analysis.qt45_error_models    # validation on synthetic reads
```

## Layout
```
PROJECT_STATE.md / .fa.md   master state (English canonical, Persian mirror)
PROTOCOL.md                 rules
ledger/                     claims, sources, disagreements, corrections (YAML)
rounds/                     round messages and rounds/raw/ (unchanged replies)
docs/                       exported Persian supplementary document (revision 14)
analysis/                   eigen_threshold, poisson_loading, triplet_cluster_fit,
                            price_check, multilevel_sim, qt45_error_models, qt45_fastq_plan.md
tests/                      pytest
i18n/                       short READMEs in other languages
```

## Contributing
Open an issue or pull request with a claim, a source and the level at which you checked it. Corrections are welcome and are logged, not erased. See `PROTOCOL.md`.

## Licence
Code: MIT (`LICENSE`). Text and ledgers: CC BY 4.0 (`CONTENT_LICENSE.md`). These are suggestions; the repository owner decides.
