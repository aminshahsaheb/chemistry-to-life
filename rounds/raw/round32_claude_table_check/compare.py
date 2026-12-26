"""Compare GPT's expected rows with the recorded blind output, file by file. Standard library only.

    python3 -I compare.py EXPECTED.tsv TABLES.tsv
"""
import csv, sys
expected_path, mine_path = sys.argv[1], sys.argv[2]
FILES = {"QTminusby5TU_NNN": "minus", "QTminusby5TU_def": "minus", "QTminusbyQT_NNN": "minus",
         "QTminusbyQT_def": "minus", "QTplusby5TU_def": "plus", "QTplusby5TU_defhex": "plus",
         "QTplusbyQT_defhex": "plus"}
with open(expected_path, newline="") as fh:
    expected = list(csv.DictReader(fh, delimiter="\t"))
sets = sorted({r["set"] for r in expected})
tables = {r["table"] for r in expected}                  # a table his format does not define is left out and counted
with open(mine_path, newline="") as fh:
    mine = list(csv.DictReader(fh, delimiter="\t"))
keys = lambda r: (r["set"], r["table"], r["key"])
assert len({(r["set"], r["strand"], r["table"], r["key"]) for r in expected}) == len(expected), "duplicate expected key"
assert len({(r["file"], r["strand"], r["set"], r["table"], r["key"]) for r in mine}) == len(mine), "duplicate output key"
print("expected rows:", len(expected), "sets:", sets)
print("output rows:", len(mine), "files:", sorted({r["file"] for r in mine}), "sets:", sorted({r["set"] for r in mine}))
total = 0
for f, strand in FILES.items():
    want = {keys(r): r["value"] for r in expected if r["strand"] == strand}
    got = {keys(r): r["value"] for r in mine if r["file"] == f and r["set"] in sets and r["table"] in tables}
    assert all(r["strand"] == strand for r in mine if r["file"] == f)
    missing = sorted(set(want) - set(got)); extra = sorted(set(got) - set(want))
    diff = sorted(k for k in set(want) & set(got) if want[k] != got[k])
    total += len(want)
    print(f"{f:20s} expected {len(want)} compared {len(set(want) & set(got))} missing {len(missing)} extra {len(extra)} different {len(diff)}")
    for k in (missing + extra + diff)[:10]:
        print("   ", k, want.get(k), got.get(k))
other = [r for r in mine if r["set"] not in sets]
print("comparisons:", total)
from collections import Counter
print("left out: tables his format does not define, in the four sets:",
      dict(sorted(Counter(r["table"] for r in mine if r["set"] in sets and r["table"] not in tables).items())))
print("left out: rows of sets his table does not cover:", len(other), sorted({r["set"] for r in other}))
