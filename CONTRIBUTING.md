# Contributing

This repository is a ledger, so contributions are small and checkable.

## What helps most
1. **A source check.** Open a cited paper or dataset and report what you actually saw, using the levels in [`ledger/SCHEMA.md`](ledger/SCHEMA.md) (`full_text`, `full_text_partial`, `publisher_page`, `abstract`, `listing_only`, `search_only`, `not_found`, `not_checked`).
2. **A correction.** Quote the claim id, say what is wrong, give the evidence. Corrections are appended to `ledger/corrections.yaml`; nothing is deleted.
3. **A computation.** Add a script under `analysis/` with a test under `tests/`. Numbers that appear in `PROJECT_STATE.md` must be reproduced by a test.
4. **Real data runs.** The one concretely new computation is the read-level analysis of the public QT45 data; see [`analysis/qt45_fastq_plan.md`](analysis/qt45_fastq_plan.md).

## Rules
- Label every claim with type, confidence and source-check level ([`PROTOCOL.md`](PROTOCOL.md)).
- "I remember it" and "a tool summarised it" are not verification; say which.
- Paraphrase and cite; do not paste long passages from papers or paywalled texts.
- Do not edit `rounds/raw/` or earlier rounds; add new files.
- English is canonical for the ledgers and `PROJECT_STATE.md`.

## Workflow
`pip install -r requirements.txt`, make the change, run `pytest`, open a pull request. The CI workflow runs the same tests.
