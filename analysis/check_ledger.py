"""Consistency check of the evidence ledger (no network, no numbers from outside).

  python3 -m analysis.check_ledger            # prints the counts and exits 1 on any problem

Checks (ledger/SCHEMA.md is the specification):
  * every id is unique inside its file and has the expected prefix (C-, S-, D-, X-);
  * required keys are present and values come from the allowed sets;
  * every source id cited by a claim exists in sources.yaml;
  * a claim with status superseded names `superseded_by`, and that claim exists;
  * where_fixed of a correction is not empty.
It does not judge whether a claim is true.
"""
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "ledger"

CLAIM_KEYS = {"id", "text", "type", "confidence", "status", "sources", "checked_by", "round"}
CLAIM_TYPE = {"observation", "experiment", "model", "inference", "hypothesis", "interpretation", "unknown"}
CLAIM_CONF = {"high", "medium", "low", "unconfirmed"}
CLAIM_STATUS = {"agreed", "open", "disputed", "withdrawn", "superseded"}
SOURCE_KEYS = {"id", "ref", "identifier", "kind", "checked_by", "status", "notes"}
SOURCE_STATUS = {"verified_by_both", "verified_by_one", "unverified", "disputed", "withdrawn"}
DISAGREEMENT_KEYS = {"id", "topic", "claude", "gpt", "status", "resolution_needs"}
DISAGREEMENT_STATUS = {"open", "resolved", "partly", "unresolved"}
CORRECTION_KEYS = {"id", "by", "was", "now", "round", "where_fixed"}


def load(name):
    return yaml.safe_load((LEDGER / f"{name}.yaml").read_text(encoding="utf-8"))[name]


def check(ledger=None):
    """Return (problems, counts). `ledger` maps file name to a list of entries (default: read the files)."""
    L = ledger or {n: load(n) for n in ("claims", "sources", "disagreements", "corrections")}
    problems = []

    def need(entries, prefix, keys, label):
        seen = set()
        for e in entries:
            i = e.get("id", "?")
            if not str(i).startswith(prefix):
                problems.append(f"{label} {i}: id does not start with {prefix}")
            if i in seen:
                problems.append(f"{label} {i}: duplicate id")
            seen.add(i)
            for k in keys - set(e):
                problems.append(f"{label} {i}: missing key {k}")
        return seen

    claim_ids = need(L["claims"], "C-", CLAIM_KEYS, "claim")
    source_ids = need(L["sources"], "S-", SOURCE_KEYS, "source")
    need(L["disagreements"], "D-", DISAGREEMENT_KEYS, "disagreement")
    need(L["corrections"], "X-", CORRECTION_KEYS, "correction")

    for c in L["claims"]:
        i = c.get("id", "?")
        if c.get("type") not in CLAIM_TYPE:
            problems.append(f"claim {i}: type {c.get('type')!r} not allowed")
        if c.get("confidence") not in CLAIM_CONF:
            problems.append(f"claim {i}: confidence {c.get('confidence')!r} not allowed")
        if c.get("status") not in CLAIM_STATUS:
            problems.append(f"claim {i}: status {c.get('status')!r} not allowed")
        for s in c.get("sources") or []:
            if s not in source_ids:
                problems.append(f"claim {i}: cites unknown source {s}")
        if c.get("status") == "superseded":
            by = c.get("superseded_by")
            by = [by] if isinstance(by, str) else list(by or [])
            if not by or any(b not in claim_ids for b in by):
                problems.append(f"claim {i}: superseded without an existing superseded_by")
    for s in L["sources"]:
        if s.get("status") not in SOURCE_STATUS:
            problems.append(f"source {s.get('id')}: status {s.get('status')!r} not allowed")
    for d in L["disagreements"]:
        if d.get("status") not in DISAGREEMENT_STATUS:
            problems.append(f"disagreement {d.get('id')}: status {d.get('status')!r} not allowed")
    for x in L["corrections"]:
        if x.get("by") not in ("claude", "gpt"):
            problems.append(f"correction {x.get('id')}: by must be claude or gpt")
        if not str(x.get("where_fixed", "")).strip():
            problems.append(f"correction {x.get('id')}: where_fixed is empty")
    return problems, {k: len(v) for k, v in L.items()}


def main():
    problems, counts = check()
    print("ledger:", ", ".join(f"{v} {k}" for k, v in counts.items()))
    for p in problems:
        print("PROBLEM:", p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
