"""Round 37: the two boundary warnings that GPT proposes (round-36 reply), at distance 1 and at distance 2.

    python3 -I boundary.py REPOSITORY

B_d = observed / null number of error pairs d positions apart that lie across a triplet boundary of frame 0.
Large-sample values, no sampling noise, by the exact formulas of ../round36_claude_checks/adjacent.py; same
mechanisms, share 0.5 %, 100 random position profiles per row (spread 0.7, rate 3.76 %).

A warning is 'silent' here when both B_1 and B_2 are at most 1.01. That threshold is only for this table; no
threshold is proposed. Reported among the profiles in which the mechanism puts C' and D0 in the direction of the claim.

'classes' is not one of GPT's mechanisms: two classes of reads in equal shares, each with its own position profile,
errors independent inside each class (the kind of C-234); the share f does not apply to it. Added after the first
run of the other seven rows.
The direction of the claim is C' > 1e-6 and D0 > 1, as in adjacent.py repair.
"""
import sys
from pathlib import Path

import numpy as np

repo = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(repo))
sys.path.insert(0, str(repo / "rounds/raw/round36_claude_checks"))
import adjacent as A  # noqa: E402
import common as K  # noqa: E402

MECHANISMS = ("uniform", "spread", "leftward", "product", "distance2", "frame", "both", "classes")


def ratios(q, mechanism, f, columns, frames, pairs, other=None, kmax=14):
    """(D per frame, B_1, B_2), with the margins and pair probabilities of adjacent.moments()."""
    linked = np.r_[False, np.diff(columns) == 1]
    if mechanism == "classes":
        margin = (q + other) / 2
        pair = (np.outer(q, q) + np.outer(other, other)) / 2
        law = (A.count_law(q) + A.count_law(other)) / 2
    elif mechanism in ("spread", "leftward"):
        if mechanism == "spread":
            margin, pair, law = A.spread(q, f / (q[:-1] * linked[1:]).sum(), linked)
        else:
            back = np.r_[False, linked[1:][::-1]]
            r = q[::-1]
            margin, pair, law = A.spread(r, f / (r[:-1] * back[1:]).sum(), back)
            margin, pair = margin[::-1], pair[::-1, ::-1]
    else:
        triplet = [c for b in frames[0] if len(b) == 3 for c in ((b[0], b[1]), (b[0], b[2]), (b[1], b[2]))]
        if mechanism == "uniform":
            margin, pair, law = A.mixture(q, f, pairs[1])
        elif mechanism == "product":
            margin, pair, law = A.mixture(q, f, pairs[1], np.array([q[i] * q[j] for i, j in pairs[1]]))
        elif mechanism == "distance2":
            margin, pair, law = A.mixture(q, f, pairs[2])
        elif mechanism == "frame":
            margin, pair, law = A.mixture(q, f, triplet)
        else:
            margin, pair, law = A.mixture(q, 2 * f, triplet + pairs[1],
                                          np.r_[np.full(len(triplet), 1 / len(triplet)),
                                                np.full(len(pairs[1]), 1 / len(pairs[1]))])
    law = law[:kmax + 1] / law[:kmax + 1].sum()
    w = A.fit(margin, law, kmax)
    null = np.einsum("k,kij->ij", law, A.W.pair_inclusion_probabilities(w, kmax))
    np.fill_diagonal(pair, 0)
    d = [sum(pair[i, j] for b in frame for i in b for j in b if i < j)
         / sum(null[i, j] for b in frame for i in b for j in b if i < j) for frame in frames]
    inside = {(i, j) for b in frames[0] for i in b for j in b if i < j}
    bs = []
    for dist in (1, 2):
        across = [p for p in pairs[dist] if p not in inside]
        bs.append(sum(pair[p] for p in across) / sum(null[p] for p in across))
    return d, bs[0], bs[1]


print(f"{'strand':6s} {'data':10s} {'claim direction':>15s} {'B_1: mean':>10s} {'B_2: mean':>10s} "
      f"{'silent: B_1 alone':>18s} {'silent: both':>13s}")
for strand in ("minus", "plus"):
    columns, frames, pairs = A.geometry(strand)
    rng = np.random.default_rng(K.seed_of("repair", strand))             # the profiles of adjacent.py repair
    profiles = [A.profile(rng, 0.0376, A.SIGMA)[columns] for _ in range(100)]
    second = np.random.default_rng(K.seed_of("boundary-classes", strand))
    others = [A.profile(second, 0.0376, A.SIGMA)[columns] for _ in range(100)]
    for mechanism in MECHANISMS:
        rows = []
        for q, other in zip(profiles, others):
            d, b1, b2 = ratios(q, mechanism, A.SHARE, columns, frames, pairs, other)
            c = d[0] - max(d[1], d[2])
            rows.append((c > 1e-6 and d[0] > 1, b1, b2))
        claim, b1, b2 = np.array(rows).T
        claim = claim.astype(bool)
        silent = lambda x: f"{np.mean(x[claim]):.0%} of {claim.sum()}" if claim.any() else "-"
        print(f"{strand:6s} {mechanism:10s} {claim.mean():15.0%} {b1.mean():10.3f} {b2.mean():10.3f} "
              f"{silent(b1 <= 1.01):>18s} {silent((b1 <= 1.01) & (b2 <= 1.01)):>13s}", flush=True)
