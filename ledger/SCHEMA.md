# Ledger schema

All ledger files are YAML, English, machine-readable. One entry = one claim, source, disagreement or correction.
Both AIs read them; humans can edit them. Keys are stable; do not rename an id after it is used.

**claims.yaml**
- `id` C-NN. `text` one sentence. `type`: observation | experiment | model | inference | hypothesis | unknown.
- `confidence`: high | medium | low | unconfirmed. `status`: agreed | open | disputed | withdrawn | superseded.
- `sources`: list of source ids. `checked_by`: {claude: level, gpt: level}. `round`: round in which the status was set.

**sources.yaml**
- `id` S-NN. `ref` citation. `identifier` DOI / arXiv id. `kind`: peer-reviewed | preprint | dataset | review | other.
- `checked_by`: per AI, one level: full_text | full_text_partial | publisher_page | abstract | listing_only | search_only | not_found | not_checked.
  A tool summary is not a verbatim reading; say so in `notes` when it applies.
- `status`: verified_by_both | verified_by_one | unverified | disputed | withdrawn (a wrong attachment or citation, kept for the record).

**disagreements.yaml** `id` D-NN, `topic`, `claude`, `gpt`, `status` (open | resolved | partly | unresolved: closed without resolution because nothing in the cycle depends on it), `resolution_needs`.

**corrections.yaml** `id` X-NN, `by` (claude | gpt), `was`, `now`, `round`, `where_fixed`.

A superseded claim carries `superseded_by: [C-NN, ...]`.

Rule: nothing is deleted. A wrong claim is marked `withdrawn` or `superseded` with a pointer, and a correction entry is added.
