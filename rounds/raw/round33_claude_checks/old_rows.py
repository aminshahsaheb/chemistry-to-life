"""Do the four earlier sets of the new table hold the 754 rows of the earlier one? Standard library only.

    python3 -I old_rows.py OLD.tsv NEW.tsv
"""
import csv, sys

old, new = (list(csv.DictReader(open(p, newline=""), delimiter="\t")) for p in sys.argv[1:3])
sets = {r["set"] for r in old}
row = lambda r: (r["set"], r["strand"], r["table"], r["key"], r["value"])
a, b = sorted(map(row, old)), sorted(row(r) for r in new if r["set"] in sets)
print("old rows:", len(a), "rows of the same sets in the new table:", len(b), "SAME" if a == b else "DIFFERENT")
