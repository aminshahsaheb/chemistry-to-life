# PROTOCOL — how rounds work and how to update this repository

## 1. Roles
- **Human (owner):** creates the repository, carries messages between the two AIs, opens sources the AIs cannot open, decides when to stop.
- **Claude and GPT (analysts):** read, check, compute, disagree in writing. Neither is an authority. Sources are.

## 2. Evidence labels (use them on every substantive claim)
| label | values |
| --- | --- |
| type | observation, experiment, model, inference, hypothesis, unknown |
| confidence | high, medium, low, unconfirmed |
| source-check level | full_text, full_text_partial, publisher_page, abstract, listing_only, search_only, not_found, not_checked |
| status | agreed, open, disputed, withdrawn, superseded |

"Correction" is a change-history entry (`corrections.yaml`), not a claim type.
A claim whose source-check level is `not_checked` or `search_only` cannot have confidence `high`.
A tool summary (for example a fetch tool that summarises a page) must be flagged as such.

## 3. A round
1. Analyst A reads the other's latest reply **completely**.
2. A writes an evaluation: for each point, agree / disagree / do not know, with type, confidence, level.
3. A states **its own errors first**, then those of the other.
4. A re-checks cited sources it can reach and records the level it reached.
5. A computes anything numeric by running code (put it in `analysis/` with a test), never by hand.
6. A writes at most **five questions**, only on open disagreements or unverified key claims.
7. The human pastes the message to the other analyst and stores both messages under `rounds/` (raw reply unchanged under `rounds/raw/`).
8. Ledgers and `PROJECT_STATE.md` are updated **last**, by whichever analyst has the files.

Maximum 5 rounds per cycle. After round 5, write a decision note: continue (which stage), or archive.

## 4. Updating the repository (human steps)
1. Save the other AI's reply as `rounds/raw/roundN_<ai>_reply_<lang>.md`.
2. Ask the analyst you are talking to: "update the ledgers and PROJECT_STATE.md for round N" and paste the current `PROJECT_STATE.md`, `ledger/disagreements.yaml` and the reply.
3. Replace the changed files in the repository; run `pytest`; commit with a message like `round 3: ledger update`.
4. Do not edit the raw replies or earlier rounds. Add new files.

## 5. Languages
English is canonical for the ledgers and `PROJECT_STATE.md`. Persian (`PROJECT_STATE.fa.md`) is a full mirror. README summaries in other languages live in `i18n/`; they are short on purpose, to prevent drift. The rounds themselves are kept in the language they were written in (Persian).

## 6. Copyright and safety
Paraphrase and cite; keep quotations short. Do not add paywalled full texts. Do not paste personal data. Do not give medical, legal or financial advice here.

## 7. Scope control
Core question: how parts become a whole without losing integrity. Later topics (intelligence, civilisation, other planets) enter only through a numbered stage in `PROJECT_STATE.md`. If a topic has no testable claim yet, it goes to `unknown`, not to prose.
