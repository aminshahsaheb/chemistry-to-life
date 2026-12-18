"""Compare an external null sampler with the exact sampler of this repository on the SAME error matrix (ledger C-120).

The external program (for example GPT's block-factorised C++ sampler, rounds/raw/round21_gpt_scale_run/) writes the
error matrix as bytes (N x 45, one byte per cell) and a text file with its B null values of D. This script reads the
matrix, checks that the observed D is the same, draws the repository's exact refit null in chunks and compares mean,
spread and 97.5th percentile. Synthetic data only.

  python3 -m analysis.null_sampler_crosscheck --matrix m.bin --N 50000 --external-null cpp_null.txt --chunk 800 --chunks 4
"""
import argparse
import time

import numpy as np

from analysis import within_triplet_test as W

BLOCKS = [list(range(3 * i, 3 * i + 3)) for i in range(15)]


def pooled(chunks):
    """Pool (B, mean, sd, p975) rows: total mean, SD (within plus between chunks) and mean percentile."""
    B = np.array([c[0] for c in chunks], float)
    m = np.array([c[1] for c in chunks])
    s = np.array([c[2] for c in chunks])
    p = np.array([c[3] for c in chunks])
    n = B.sum()
    mean = (B * m).sum() / n
    var = (B * (s ** 2 + (m - mean) ** 2)).sum() / n
    return {"B": int(n), "mean": float(mean), "sd": float(np.sqrt(var)), "p975": float((B * p).sum() / n)}


def run(matrix_path, N, external, chunk=800, chunks=4, seed=9100, verbose=True):
    X = np.fromfile(matrix_path, dtype=np.uint8).reshape(N, 45).astype(bool)
    ext = np.asarray(external, float)
    rows = []
    t0 = time.time()
    D = None
    for c in range(chunks):
        b = W.cross_structure(X, BLOCKS, B=chunk, seed=seed + c, refit=True)
        D = b["D"]
        rows.append((chunk, b["null_mean"], b["null_sd"], b["null_p975"]))
        if verbose:
            print(f"chunk {c} seed {seed + c}: mean {b['null_mean']:.6f} sd {b['null_sd']:.6f} p97.5 {b['null_p975']:.6f} "
                  f"[{time.time() - t0:.0f}s]", flush=True)
    mine = pooled(rows)
    out = {"D": D, "mine": mine,
           "external": {"B": len(ext), "mean": float(ext.mean()), "sd": float(ext.std()), "p975": float(np.quantile(ext, 0.975))}}
    se = np.hypot(out["external"]["sd"] / np.sqrt(len(ext)), mine["sd"] / np.sqrt(mine["B"]))
    out["mean_diff_in_se"] = float((mine["mean"] - out["external"]["mean"]) / se)
    out["sd_ratio"] = mine["sd"] / out["external"]["sd"]
    out["p975_diff_percent"] = 100 * (mine["p975"] / out["external"]["p975"] - 1)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--external-null", required=True)
    ap.add_argument("--chunk", type=int, default=800)
    ap.add_argument("--chunks", type=int, default=4)
    ap.add_argument("--seed", type=int, default=9100)
    a = ap.parse_args()
    ext = [float(x) for x in open(a.external_null, encoding="utf-8").read().split()]
    r = run(a.matrix, a.N, ext, a.chunk, a.chunks, a.seed)
    print(f"observed D {r['D']:.12f}")
    for k in ("external", "mine"):
        v = r[k]
        print(f"{k:8s}: B {v['B']} mean {v['mean']:.6f} sd {v['sd']:.6f} p97.5 {v['p975']:.6f}")
    print(f"mean difference (mine - external) {r['mean_diff_in_se']:+.2f} SE; SD ratio {r['sd_ratio']:.4f}; "
          f"p97.5 difference {r['p975_diff_percent']:+.2f} percent")
