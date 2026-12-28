"""Table of null_through_selection.jsonl: python3 -I summarize.py null_through_selection.jsonl. Standard library only."""
import json
import sys
from collections import defaultdict
from statistics import mean

cells = defaultdict(list)
for line in open(sys.argv[1]):
    if line.strip():
        d = json.loads(line)
        cells[(d["N"], d["q"], d["strand"])].append(d)
print("N       rate  strand sets | set        kept    mean R0  R0>1  mean C    mean Z   min Z  max Z")
for (n, q, strand), data in sorted(cells.items()):
    for name in ("all", "S0-model", "S0-anchor"):
        v = [d[name] for d in data]
        print(f"{n:6d} {q:5.3f}  {strand:5s}  {len(v):3d} | {name:9s} {mean(x['reads'] for x in v) / n:6.3f}   "
              f"{mean(x['R0'] for x in v):6.3f}  {sum(x['R0'] > 1 for x in v):2d}/{len(v):<2d} {mean(x['C'] for x in v):+7.3f}  "
              f"{mean(x['Z'] for x in v):+6.2f}  {min(x['Z'] for x in v):+6.2f} {max(x['Z'] for x in v):+6.2f}")
print()
everything = [d for data in cells.values() for d in data]
for label, keep in (("all data sets", lambda d: True), ("rate 0.005", lambda d: d["q"] == 0.005),
                    ("rates 0.02 and 0.05", lambda d: d["q"] > 0.005)):
    group = [d for d in everything if keep(d)]
    dz = [d["S0-anchor"]["Z"] - d["S0-model"]["Z"] for d in group]
    print(f"{label:20s}: {len(group):2d} sets; Z(anchor) - Z(model) mean {mean(dz):+.2f}, from {min(dz):+.2f} to {max(dz):+.2f}; "
          f"R0 > 1 in model {sum(d['S0-model']['R0'] > 1 for d in group)}, in anchor "
          f"{sum(d['S0-anchor']['R0'] > 1 for d in group)}, in all {sum(d['all']['R0'] > 1 for d in group)}")
