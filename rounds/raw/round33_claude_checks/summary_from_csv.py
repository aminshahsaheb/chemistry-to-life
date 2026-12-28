"""Medians and ranges from GPT's CSV, to compare with the table of his summary. Standard library only.

    python3 -I summary_from_csv.py HIS.csv
"""
import csv, statistics, sys

rows = list(csv.DictReader(open(sys.argv[1], newline="")))


def cell(values, scale=1.0, digits=3):
    v = [float(x) * scale for x in values if x != ""]
    return "n/e" if not v else f"{statistics.median(v):.{digits}f} ({min(v):.{digits}f} to {max(v):.{digits}f})"


for strand in ("minus", "plus"):
    for name in ("S0-model", "S0-anchor", "S0-save1", "no-pair truth"):
        g = [r for r in rows if r["strand"] == strand and r["set"] == name]
        estimable = sum(r["E"] != "" for r in g)
        print(f"{strand:5s} {name:13s} admitted % {cell([r['pair_admission'] for r in g], 100, 1)}; "
              f"R0 {cell([r['R0'] for r in g])}; R1 {cell([r['R1'] for r in g])}; R2 {cell([r['R2'] for r in g])}; "
              f"E in {estimable}/{len(g)}: {cell([r['E'] for r in g])}")
