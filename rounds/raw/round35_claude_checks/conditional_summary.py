"""Round 35: share of data sets rejected at 5% by each null, with 95% Wilson intervals.

    python3 -I conditional_summary.py conditional_results.jsonl
"""
import json
import math
import sys
from pathlib import Path


def wilson(x, n, z=1.959964):
    p, d = x / n, 1 + z * z / n
    centre, half = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return centre - half, centre + half


def mean(values):
    values = list(values)
    return sum(values) / len(values)


rows = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines()]
names = list(dict.fromkeys(r["scenario"] for r in rows))
print(f"{len(rows)} data sets, 3,000 reads each, 99 null draws; rejected when at most 4 draws reach the observed C\n")
print(f"{'scenario':13s} {'sets':>4s} {'mean C':>8s} | {'null':7s} {'rejected':>8s}  {'95% interval':15s} "
      f"{'(-)':>6s} {'(+)':>6s} {'null mean':>9s} {'null SD':>8s}")
for name in names:
    group = [r for r in rows if r["scenario"] == name]
    for method in ("margins", "plug-in"):
        hits = [r[method]["reach"] <= 4 for r in group]
        low, high = wilson(sum(hits), len(hits))
        by = [mean(h for h, r in zip(hits, group) if r["strand"] == s) for s in ("minus", "plus")]
        head = f"{name:13s} {len(group):4d} {mean(r['C'] for r in group):8.4f}" if method == "margins" else " " * 27
        print(f"{head} | {method:7s} {mean(hits):8.1%}  {low:6.1%} to {high:5.1%} {by[0]:6.1%} {by[1]:6.1%} "
              f"{mean(r[method]['mean'] for r in group):9.4f} {mean(r[method]['sd'] for r in group):8.4f}")
print("\nboth nulls on the same data sets: rejected by both / only by margins / only by plug-in")
for name in names:
    group = [r for r in rows if r["scenario"] == name]
    a = [r["margins"]["reach"] <= 4 for r in group]
    b = [r["plug-in"]["reach"] <= 4 for r in group]
    print(f"{name:13s} {sum(x and y for x, y in zip(a, b)):4d} / {sum(x and not y for x, y in zip(a, b)):3d} / "
          f"{sum(y and not x for x, y in zip(a, b)):3d}")
print(f"\nshare of reads kept by the rule, mean over all data sets: {mean(r['kept'] for r in rows) / 3000:.1%}")
