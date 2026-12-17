"""Calibration of D against its own null on synthetic data (PREREG v0.5 section 5; ledger C-107 to C-110).

For every scenario: K independent data sets of N reads; for each, the frame scan (R0, R1, R2, E), D, and D against
(a) the null with the fitted rates held fixed and (b) the null that refits the rates on every draw (`refit`).
Reported: mean ratio D / null mean, share of data sets with D above the null 97.5th percentile. Descriptive only.
Synthetic data written by Claude (plus GPT's specifications of round 19); nothing here touches real reads.

  python3 -m analysis.d_null_calibration --K 6 --B 200 --Bref 100            # all scenarios
  python3 -m analysis.d_null_calibration --only ind0.005 ind0.02 --K 60 --B 300
"""
import argparse
import time

import numpy as np

from analysis import triplet_scenarios as S
from analysis import within_triplet_test as W


def scenarios(rng, N):
    tri = lambda: S.gen_triplet(rng, N)
    return {
        "ind0.005": ("minus", lambda: S.gen_rate(rng, N, 0.005)),
        "ind0.01": ("minus", lambda: S.gen_rate(rng, N, 0.01)),
        "ind0.02": ("minus", lambda: S.gen_rate(rng, N, 0.02)),
        "ind0.05": ("minus", lambda: S.gen_rate(rng, N, 0.05)),
        "parity": ("minus", lambda: S.gen_parity(rng, N)),
        "hidden-alt-50/50": ("minus", lambda: S.gen_hidden_profiles(rng, N)),
        "hidden-90/10 (GPT A)": ("minus", lambda: S.gen_classes(rng, N, (0.9, 0.1), (-0.004, 0.036))),
        "hidden-70/20/10 (GPT B)": ("minus", lambda: S.gen_classes(rng, N, (0.7, 0.2, 0.1), (-0.003, 0.006, 0.009))),
        "triplet clustering": ("minus", tri),
        "proximity": ("minus", lambda: S.gen_proximity(rng, N)),
        "whole triplet 5%": ("minus", lambda: S.gen_full_triplet(rng, N, 0.05)),
        "(+) hexamer independent": ("plus", lambda: S.gen_hexamer(rng, N, "independent")),
        "(+) hexamer burst": ("plus", lambda: S.gen_hexamer(rng, N, "burst")),
        "(+) triplet clustering + hexamer burst": ("plus", lambda: S.gen_hexamer(rng, N, "burst", triplets=S.gen_triplet(rng, N)[:, W.PLUS_COLUMNS])),
    }


def one(X, geometry, B, Bref, seed):
    if geometry == "plus":
        X, _ = W.plus_matrix(X)
        blocks, seg = W.PLUS39_BLOCKS, W.PLUS39_SEGMENTS
    else:
        blocks, seg = W.MINUS_BLOCKS, None
    sc = W.frame_scan(X, segments=seg)
    out = dict(R=[sc[s]["ratio"] for s in (0, 1, 2)], E=W.contrast_E(sc))
    a = W.cross_structure(X, blocks, B=B, seed=seed)
    out.update(D=a["D"], fixed=a["ratio_to_null"], fixed_exc=a["D"] > a["null_p975"])
    if Bref:
        b = W.cross_structure(X, blocks, B=Bref, seed=seed, refit=True)
        out.update(refit=b["ratio_to_null"], refit_exc=b["D"] > b["null_p975"])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--N", type=int, default=50000)
    ap.add_argument("--K", type=int, default=6)
    ap.add_argument("--B", type=int, default=200)
    ap.add_argument("--Bref", type=int, default=100, help="draws for the refit null (0 = skip)")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--only", nargs="*", help="scenario names")
    a = ap.parse_args(argv)
    rng = np.random.default_rng(a.seed)
    sc = scenarios(rng, a.N)
    print(f"N={a.N}, K={a.K} data sets per row, B={a.B} fixed-rate draws, {a.Bref} refit draws, seed {a.seed}")
    print("| scenario | R0 / R1 / R2 (median) | E (median) | D (median) | D / null, fixed rates | above 97.5th | D / null, refit | above 97.5th |")
    print("|---|---|---|---|---|---|---|---|")
    for name, (geo, gen) in sc.items():
        if a.only and name not in a.only:
            continue
        t = time.time()
        rs = [one(gen(), geo, a.B, a.Bref, k) for k in range(a.K)]
        R = np.median([r["R"] for r in rs], axis=0)
        Es = [r["E"] for r in rs if r["E"] is not None]
        fr = f"{np.mean([r['refit'] for r in rs]):.2f} | {np.mean([r['refit_exc'] for r in rs]):.2f}" if a.Bref else "- | -"
        print(f"| {name} | {R[0]:.2f} / {R[1]:.2f} / {R[2]:.2f} | {(f'{np.median(Es):.2f}' if Es else 'n/e')} | {np.median([r['D'] for r in rs]):.3f} | "
              f"{np.mean([r['fixed'] for r in rs]):.2f} | {np.mean([r['fixed_exc'] for r in rs]):.2f} | {fr} |  <!-- {time.time() - t:.0f}s -->", flush=True)


if __name__ == "__main__":
    main()
