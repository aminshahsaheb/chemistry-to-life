"""Round 37: what E1 (share of error-free reads minus the product of 1 - rate) is when positions ARE independent.

    python3 -I e1_selection.py REPOSITORY W

E1 is descriptive. This asks how far the choice of reads alone moves it, and what a common read factor does to it.
Synthetic reads: independent substitutions in the 45 window positions, lognormal position factor of the odds
(spread 0.7); the mean rate is the one that gives each strand's published perfect share if all positions were equal
((-) 0.109, (+) 0.435). Sets: all reads (S0-direct), S0-anchor, S0-model, by the compiled rule of round 36.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

repo, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
checks = repo / "rounds/raw/round36_claude_checks"
sys.path.insert(0, str(checks))
import common as K  # noqa: E402

subprocess.run(["gcc", "-O3", "-mpopcnt", "-shared", "-fPIC", "-w", "-o", str(work / "rule.so"),
                str(checks / "rule_engine.c")], check=True)
engine = K.Engine(repo, work)
bits = np.arange(45, dtype=np.uint64)
CHUNK, CHUNKS = 500_000, 4

print(f"{CHUNK * CHUNKS} synthetic reads per row. gap = observed error-free share - product of (1 - rate), in percentage points")
print(f"{'strand':6s} {'read factor':>11s}  " + "  ".join(f"{s:>26s}" for s in ("S0-direct (all reads)", "S0-anchor", "S0-model")))
print(f"{'':6s} {'':>11s}  " + "  ".join(f"{'kept    error-free     gap':>26s}" for _ in range(3)))
for strand, perfect in (("minus", 0.109), ("plus", 0.435)):
    rate = 1 - perfect ** (1 / 45)
    for quality in (0.0, 0.5):
        total, kept_total = np.zeros(3), np.zeros((3, 46))     # reads; per set: errors per position, then perfect reads
        rng = np.random.default_rng(K.seed_of("e1", strand, quality))
        profile_rng_seed = K.seed_of("e1-profile", strand)
        for _ in range(CHUNKS):
            # one position profile for all chunks of a strand: drawn first from its own generator
            q = np.exp(0.7 * np.random.default_rng(profile_rng_seed).standard_normal(45))
            q *= rate / q.mean()
            odds = q / (1 - q)
            if quality:
                odds = odds * np.exp(quality * rng.standard_normal(CHUNK) - quality ** 2 / 2)[:, None]
            hit = rng.random((CHUNK, 45)) < odds / (1 + odds)
            letters = ((engine.geometry[strand][0][13:58] + rng.integers(1, 4, (CHUNK, 45))) % 4).astype(np.uint8)
            letters[~hit] = 0
            mask = np.ascontiguousarray((hit.astype(np.uint64) << bits).sum(1, dtype=np.uint64))
            letters = np.ascontiguousarray(letters)
            for s, unique in enumerate((None, 0, 1)):
                keep = np.ones(CHUNK, bool) if unique is None else engine.select(strand, mask, letters, unique)
                total[s] += keep.sum()
                kept_total[s, :45] += hit[keep].sum(0)
                kept_total[s, 45] += (~hit[keep].any(1)).sum()
        cells = []
        for s in range(3):
            q_hat = kept_total[s, :45] / total[s]
            p0 = kept_total[s, 45] / total[s]
            cells.append(f"{100 * total[s] / (CHUNK * CHUNKS):5.1f}%  {100 * p0:8.2f}%  {100 * (p0 - np.prod(1 - q_hat)):+7.2f}")
        print(f"{strand:6s} {quality:11.1f}  " + "  ".join(f"{c:>26s}" for c in cells))
