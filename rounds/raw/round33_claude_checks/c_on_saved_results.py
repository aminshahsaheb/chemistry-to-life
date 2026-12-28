"""POST HOC, on the saved OPEN7-B3 run: the difference contrast C = R0 - max(R1, R2) that GPT proposed in round 32.

    python3 -I c_on_saved_results.py RESULTS_DIR
"""
import json, statistics, sys
from pathlib import Path

data = [json.load(open(f)) for f in sorted(Path(sys.argv[1]).glob("s0*.json"))]
assert len(data) == 240
c = lambda s: s["R0"] - max(s["R1"], s["R2"])
for rate in ("s000", "s005", "s020"):
    group = [d for d in data if d["arm"].startswith(rate)]
    if rate != "s000":
        v = [c(d["reads_without_pair"]) for d in group]
        print(f"{rate} reads without a pair : C from {min(v):.2f} to {max(v):.2f} over {len(v)} data sets")
        positive = sum(d["reads_without_pair"]["R0"] > 1 and c(d["reads_without_pair"]) > 0 for d in group)
        print(f"{rate} reads without a pair : 'R0 > 1 and C > 0' in {positive} of {len(group)} data sets")
    for name in ("S0-model", "S0-anchor"):
        medians = []
        for arm in sorted({d["arm"] for d in group}):
            for strand in ("minus", "plus"):
                medians.append(statistics.median(c(d["sets"][name]) for d in group
                                                 if d["arm"] == arm and d["strand"] == strand))
        print(f"{rate} {name:9s}            : median C per arm and strand from {min(medians):.2f} to {max(medians):.2f}")
