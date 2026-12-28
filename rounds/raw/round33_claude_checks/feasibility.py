"""What one null draw of the two proposals of round 32 costs on this machine (one core). Synthetic reads only.

    python3 -I feasibility.py REPO LIB.so

A draw of the calibration (proposal for OPEN-8) is: exact conditional-Bernoulli positions for every read of a set, then
R0, R1 and R2 with refitted rates. A draw of the difference test (question 2) also needs the alignment of every
synthetic read with two or more errors; LIB.so (edit_cost.c) is used for that, faster than the pipeline's aligner.
"""
import ctypes, sys, time
import numpy as np

sys.path.insert(0, sys.argv[1])
from analysis import within_triplet_test as W  # noqa: E402

lib = ctypes.CDLL(sys.argv[2])
rng = np.random.default_rng(33)
# rates 2 x sizes 2 x profiles 2 x read heterogeneity 2 = 16 cells if the seven files of a family cover both strands;
# 32 if the strand is a factor of its own; 48 if 'no heterogeneity' is a third level
CALIBRATION_CELLS = (16, 32, 48)
OUTER, NULL_DRAWS, FILES, SETS = 200, 1999, 7, 2


def align_seconds(Y):
    ref = rng.integers(0, 4, 74).astype(np.uint8)
    reads = np.tile(ref, (len(Y), 1))
    rows, cols = np.nonzero(Y)
    reads[rows, 13 + cols] = (reads[rows, 13 + cols] + rng.integers(1, 4, len(rows))) % 4
    hard = np.ascontiguousarray(reads[Y.sum(axis=1) >= 2])
    cost, many = np.empty(len(hard), dtype=np.int16), np.empty(len(hard), dtype=np.uint8)
    start = time.perf_counter()
    lib.edit_cost_ways(hard.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(len(hard)), ctypes.c_int(74),
                       ref.ctypes.data_as(ctypes.c_void_p), cost.ctypes.data_as(ctypes.c_void_p),
                       many.ctypes.data_as(ctypes.c_void_p))
    return time.perf_counter() - start, len(hard)


def draw(N, rate):
    X = rng.random((N, 45)) < rate
    w, k = W.position_weights(X), X.sum(axis=1)
    times = []
    for _ in range(5):
        start = time.perf_counter()
        Y = W.sample_conditional_bernoulli(w, k, rng)
        W.frame_scan(Y)
        times.append(time.perf_counter() - start)
    a, hard = align_seconds(Y)
    return float(np.median(times)), a, hard


print("N       rate    sample+R0,R1,R2 s   alignment s (reads aligned)")
cost = {}
for N in (45000, 400000):
    for rate in (0.005, 0.02):
        s, a, hard = draw(N, rate)
        cost[N, rate] = (s, a)
        print(f"{N:<7d} {rate:<7g} {s:<19.3f} {a:.3f} ({hard})")
s = np.mean([cost[45000, r][0] for r in (0.005, 0.02)])
per_outer = FILES * SETS * NULL_DRAWS * s
for cells in CALIBRATION_CELLS:
    print(f"calibration as written, {cells} cells: {cells * OUTER * per_outer / 3600:,.0f} core-hours "
          f"({cells} x {OUTER} outer x {NULL_DRAWS} draws x {FILES} files x {SETS} sets x {s:.3f} s)")
# the difference test on real-sized files: D2 reads per file from TRACK_A_RESULT_run1.md
d2 = (421907, 490992, 329796, 510723, 257706, 362944, 168964)
per_read = np.mean([(cost[400000, r][0] + cost[400000, r][1]) / 400000 for r in (0.005, 0.02)])
print(f"difference test on real data, 4999 draws over {sum(d2):,} D2 reads: "
      f"about {4999 * sum(d2) * per_read / 3600:,.0f} core-hours")
