"""Round 35: the time the conditional test needs at the sizes of the seven files, and the cost of the plug-in
validation proposed in round 34.

    python3 -I conditional_cost.py REPOSITORY W          (W holds engine.so, built as in conditional_test.py)

Synthetic reads: as many as the authors' filter keeps in each file, with the one rate per position that reproduces
the file's perfect share (analysis/results/TRACK_A_RESULT_run1.md). One null draw = copy the hub, run the chain
(SWEEPS moves per substitution), count the pairs; timed for both sets of every file, on one core.
"""
import ctypes
import re
import sys
import time
from pathlib import Path

import numpy as np

repo = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(Path(__file__).resolve().parent))
import conditional_test as C  # noqa: E402

kit = C.Kit(str(repo), sys.argv[2])
rows = re.findall(r"\| `(QT\w+)` \| (\w+) \| \d+ \| (\d+) \| [\d.]+ \| \d+ \| ([\d.]+) \|",
                  (repo / "analysis/results/TRACK_A_RESULT_run1.md").read_text(encoding="utf-8"))
assert len(rows) == 7
rng = np.random.default_rng(1)
draw_total = setup_total = 0.0
print(f"{'file':20s} {'reads':>7s} {'rate':>6s}  set        kept   substitutions  set-up s  one draw s")
for name, strand, reads, share in rows:
    strand = "minus" if strand in ("minus", "-") or "minus" in name else "plus"
    n, rate = int(reads), 1 - float(share) ** (1 / 45)
    ref = kit.geometry[strand][0]
    hit = rng.random((n, 45)) < rate
    letters = np.ascontiguousarray(np.where(hit, (ref[13:58] + rng.integers(1, 4, (n, 45))) % 4, 0), np.uint8)
    mask = np.ascontiguousarray((hit.astype(np.uint64) << np.arange(45, dtype=np.uint64)).sum(1, dtype=np.uint64))
    del hit
    for label, unique in (("S0-model", 1), ("S0-anchor", 0)):
        start = time.time()
        keep = kit.select(strand, mask, letters, unique)
        m, l = np.ascontiguousarray(mask[keep]), np.ascontiguousarray(letters[keep])
        tables = kit.tables(strand, m)
        owner, pos = np.nonzero(C.bits(m))
        owner, pos = np.ascontiguousarray(owner, np.int32), np.ascontiguousarray(pos, np.uint8)
        setup = time.time() - start
        seed = ctypes.c_uint64(7)
        state = [owner, pos, m, l]
        times = []
        for _ in range(4):                      # the first pass warms the table of decisions and is not counted
            start = time.time()
            s = [a.copy() for a in state]
            kit.so.swap_chain(C.SWEEPS * len(owner), len(owner), *[C.ptr(a) for a in s], C.ptr(ref), unique,
                              ctypes.byref(seed))
            kit.contrast(strand, s[2], tables)
            times.append(time.time() - start)
        one = float(np.mean(times[1:]))
        draw_total += one
        setup_total += setup
        print(f"{name:20s} {n:7d} {rate:6.2%}  {label:9s} {int(keep.sum()):7d} {len(owner):14d} {setup:9.2f} {one:11.3f}")

for draws in (999, 9999):
    print(f"all 7 files x 2 sets, hub and {draws} draws: {(setup_total + (draws + 1) * draw_total) / 3600:.1f} core-hours")

# The plug-in validation of round 34: every one of 1,000 validation families estimates its own rates and calibrates
# anew on 1,000 training families. Seconds per file as recorded in round34_claude_checks/grid_and_cost.txt.
recorded = (repo / "rounds/raw/round34_claude_checks/grid_and_cost.txt").read_text()
seconds = {int(n): float(t) for n, t in re.findall(r"(\d+) reads, rate 0\.05: ([\d.]+) s", recorded)}
total_reads = sum(int(r[2]) for r in rows)
for label, family in (("50,000 reads per file", 7 * seconds[50_000]),
                      ("the real file sizes", total_reads / 400_000 * seconds[400_000])):
    print(f"nested plug-in validation, one cell, {label}: {family:.1f} s per family, "
          f"{1000 * 1000 * family / 3600:,.0f} core-hours")
