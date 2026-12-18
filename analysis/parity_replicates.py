"""Replicates of the parity check against the refit null (ledger C-116). Synthetic data only.

GPT's parity profile (C-99; hot rate 0.15, cold 0.005, pairwise-balanced hidden profile) is simulated on K independent
matrices; every matrix is compared with the refit null of D (`cross_structure(refit=True)`). Descriptive only; the
percentile is rough for small B.

  python3 -m analysis.parity_replicates --N 50000 --K 8 --B 250 --seed 31000 --csv analysis/results/parity_replicates_N50k_B250.csv   # about 3 minutes
"""
import argparse
import time

import numpy as np

from analysis import triplet_scenarios as S
from analysis import within_triplet_test as W

BLOCKS = [list(range(3 * i, 3 * i + 3)) for i in range(15)]


def run(N=50000, K=8, B=250, seed=31000, verbose=True):
    rows = []
    t0 = time.time()
    for r in range(K):
        X = S.gen_parity(np.random.default_rng(seed + r), N)
        b = W.cross_structure(X, BLOCKS, B=B, seed=seed + 1000 + r, refit=True)
        rows.append({"seed": seed + r, "D": b["D"], "null_mean": b["null_mean"], "p975": b["null_p975"],
                     "at_or_above": b["n_null_at_or_above"], "B": B})
        if verbose:
            x = rows[-1]
            print(f"rep {r} seed {x['seed']}: D {x['D']:.5f} null {x['null_mean']:.5f} ratio {x['D'] / x['null_mean']:.3f} "
                  f"p97.5 {x['p975']:.5f} at-or-above {x['at_or_above']}/{B} [{time.time() - t0:.0f}s]", flush=True)
    return rows


def summary(rows):
    ratio = np.array([x["D"] / x["null_mean"] for x in rows])
    return {"ratio_mean": float(ratio.mean()), "ratio_min": float(ratio.min()), "ratio_max": float(ratio.max()),
            "above_p975": int(sum(x["D"] > x["p975"] for x in rows)), "K": len(rows),
            "mean_exceed_fraction": float(np.mean([x["at_or_above"] / x["B"] for x in rows]))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=50000)
    ap.add_argument("--K", type=int, default=8)
    ap.add_argument("--B", type=int, default=250)
    ap.add_argument("--seed", type=int, default=31000)
    ap.add_argument("--csv", default=None, help="write one row per matrix (used by analysis/make_figures.py)")
    a = ap.parse_args()
    rows = run(a.N, a.K, a.B, a.seed)
    if a.csv:
        with open(a.csv, "w", encoding="utf-8") as f:
            f.write("seed,N,B,D,null_mean,null_p975,draws_at_or_above_D\n")
            for x in rows:
                f.write(f"{x['seed']},{a.N},{x['B']},{x['D']!r},{x['null_mean']!r},{x['p975']!r},{x['at_or_above']}\n")
    s = summary(rows)
    print("ratio mean %.3f range %.3f-%.3f; D above own p97.5: %d/%d; mean exceed fraction %.3f"
          % (s["ratio_mean"], s["ratio_min"], s["ratio_max"], s["above_p975"], s["K"], s["mean_exceed_fraction"]))
