"""Calibration of the parametric bootstrap for DeltaBIC with duplicated reads (simulation).

Question: when reads come in families (copies of one molecule, variable family size, optionally with
extra errors), does `parametric_delta_bic(..., families=ids)` reject a true null at about the
nominal rate, while the naive call (every read independent) does not? And does it keep power?

Design: K datasets per scenario, G molecules each, family size geometric (mean 5), B bootstrap
replicates per dataset, alpha = 0.05. Reports the rejection rate with a 95% Wilson interval.
A calibration claim needs the nominal 0.05 inside the interval AND K large enough that the interval
is narrow; the committed pytest check is only a coarse regression guard, not this calibration.

Usage: python -m analysis.bootstrap_calibration --K 200 --B 199 [--pair ind-clu|het-cluhet] [--G 120] [--seed 11]
Limits: simulated error structures only; identical or near-identical copies; one model pair per run.
"""
import argparse
import math
import numpy as np
from analysis import qt45_error_models as Q

ALPHA = 0.05


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def make_data(rng, G, gen, noise):
    mols = gen(rng, G)
    sizes = rng.geometric(0.2, size=G)
    fam = np.repeat(np.arange(G), sizes)
    X = np.repeat(mols, sizes, axis=0).copy()
    if noise > 0:  # near-copies: extra independent single-triplet errors in some reads
        hit = np.where(rng.random(len(X)) < noise)[0]
        pos = rng.integers(0, X.shape[1], size=len(X))
        for i in hit:
            X[i, pos[i]] = min(3, X[i, pos[i]] + 1)
    return X, fam


def scenario(name, gen, null, alt, K, B, G, noise, seed):
    rng = np.random.default_rng(seed)
    naive = aware = 0
    for k in range(K):
        X, fam = make_data(rng, G, gen, noise)
        naive += Q.parametric_delta_bic(X, null, alt, B=B, seed=k)["p_mc"] <= ALPHA
        aware += Q.parametric_delta_bic(X, null, alt, B=B, seed=k, families=fam)["p_mc"] <= ALPHA
    rows = []
    for label, k_ in (("naive", naive), ("family-aware", aware)):
        lo, hi = wilson(k_, K)
        rows.append(f"{name:34s} {label:13s} rejects {k_:4d}/{K} = {k_ / K:.3f}  95% CI [{lo:.3f}, {hi:.3f}]")
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=200)
    ap.add_argument("--B", type=int, default=199)
    ap.add_argument("--G", type=int, default=120)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--pair", default="ind-clu", choices=["ind-clu", "het-cluhet"])
    a = ap.parse_args()
    null, alt = a.pair.split("-")
    gen_null = Q.sim_ind if null == "ind" else Q.sim_het
    gen_alt = (lambda r, n: Q.sim_clu(r, n, tau=0.137)) if alt == "clu" else (lambda r, n: Q.sim_cluhet(r, n))
    print(f"pair {null} vs {alt}, K={a.K}, B={a.B}, G={a.G}, seed={a.seed}, alpha={ALPHA}")
    for noise in (0.0, 0.2):
        for row in scenario(f"null, copies noise={noise}", gen_null, null, alt, a.K, a.B, a.G, noise, a.seed):
            print(row)
    for row in scenario("power (clustered data)", gen_alt, null, alt, a.K, a.B, max(a.G, 300), 0.0, a.seed + 1):
        print(row)
