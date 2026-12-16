"""Synthetic scenarios for validating the within-triplet statistic (and for showing where the old
ind_pos vs clu_pos pair fails). Nothing here touches real reads.

Every generator returns a boolean matrix X (N reads x 45 positions; True = error) from a numpy Generator.
Scenarios (all mine; an independent generator written by the second analyst is still wanted, PREREG OPEN-4):
  independent       errors independent, 45 own rates; rates constant inside a triplet ('const') or
                    different inside it ('wobble' = 0.02/0.05/0.16 times a triplet factor)
  read heterogeneity  every read multiplies all its rates by a gamma factor (shape given)
  triplet           a triplet is 'bad' with probability tau_t; a bad triplet has 1, 2 or 3 wrong nt
  proximity         an error seed spills onto the next position / the one after, ignoring triplet borders
Run `python3 -m analysis.triplet_scenarios` to print the calibration tables (ledger C-84, C-85).
"""
import argparse
import time

import numpy as np

from analysis import qt45_error_models as Q
from analysis import within_triplet_test as W

T, P = 15, 45


def rates45(rng, kind="const", sd=0.5):
    mult = np.exp(rng.normal(0, sd, T))
    r = np.repeat(0.06 * mult, 3) if kind == "const" else (np.array([0.02, 0.05, 0.16])[None, :] * mult[:, None]).ravel()
    return np.clip(r, 1e-4, 0.5)


def gen_independent(rng, N, r, read_shape=None):
    if read_shape is None:
        Pm = np.broadcast_to(r, (N, P))
    else:
        Pm = np.clip(r[None] * rng.gamma(read_shape, 1.0 / read_shape, (N, 1)), 0, 0.9)
    return rng.random((N, P)) < Pm


def gen_triplet(rng, N, tau0=0.137, pi=(0.80, 0.18, 0.02), wt=(0.2, 0.3, 0.5), read_shape=None):
    tau = np.clip(tau0 * np.exp(rng.normal(0, 0.3, T)), 0, 0.9)[None, :]
    if read_shape:
        tau = np.clip(tau * rng.gamma(read_shape, 1.0 / read_shape, (N, 1)), 0, 0.9)
    bad = rng.random((N, T)) < tau
    m = rng.choice([1, 2, 3], size=(N, T), p=list(pi))
    sc = np.log(np.array(wt))[None, None, :] + rng.gumbel(size=(N, T, 3))
    rank = np.argsort(np.argsort(-sc, axis=2), axis=2)
    return ((rank < m[:, :, None]) & bad[:, :, None]).reshape(N, P)


def gen_proximity(rng, N, base=0.034, phi1=0.35, phi2=0.12):
    s = rng.random((N, P)) < base
    X = s.copy()
    X[:, 1:] |= s[:, :-1] & (rng.random((N, P - 1)) < phi1)
    X[:, 2:] |= s[:, :-2] & (rng.random((N, P - 2)) < phi2)
    return X


def add_floor(rng, X, f):
    return X | (rng.random(X.shape) < f)


def triplet_counts(X):
    return X.reshape(len(X), T, 3).sum(axis=2)


def excess_ratio(scan):
    """(R0 - 1) / (max(R1, R2) - 1): about 2 for pure triplet dependence, about 1 for proximity (C-85)."""
    return (scan[0]["ratio"] - 1.0) / max(max(scan[1]["ratio"], scan[2]["ratio"]) - 1.0, 1e-9)


def old_pair_dbic(X):
    r = Q.compare(triplet_counts(X), models=("ind_pos", "clu_pos"))
    b = {f["model"]: f["bic"] for f in r["fits"]}
    return b["ind_pos"] - b["clu_pos"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--N", type=int, default=100000)
    ap.add_argument("--K", type=int, default=20, help="replicates per scenario")
    ap.add_argument("--seed", type=int, default=11)
    a = ap.parse_args(argv)
    rng = np.random.default_rng(a.seed)
    N = a.N
    scen = [("1 independent, rates constant inside triplets (ind_pos exactly right)", lambda: gen_independent(rng, N, rates45(rng, "const"))),
            ("2 independent, rates differ inside triplets (wobble)", lambda: gen_independent(rng, N, rates45(rng, "wobble"))),
            ("3 independent, constant-in-triplet + read heterogeneity (gamma 4)", lambda: gen_independent(rng, N, rates45(rng, "const"), 4.0)),
            ("4 independent, wobble + read heterogeneity (gamma 4)", lambda: gen_independent(rng, N, rates45(rng, "wobble"), 4.0)),
            ("5 independent, wobble + strong read heterogeneity (gamma 1.5)", lambda: gen_independent(rng, N, rates45(rng, "wobble"), 1.5)),
            ("6 TRIPLET clustering", lambda: gen_triplet(rng, N)),
            ("7 triplet clustering + read heterogeneity (gamma 4)", lambda: gen_triplet(rng, N, read_shape=4.0)),
            ("8 generic PROXIMITY dependence", lambda: gen_proximity(rng, N))]
    for name, g in scen:
        t = time.time()
        d, z, R, ex = [], [], [], []
        for _ in range(a.K):
            X = g()
            d.append(old_pair_dbic(X))
            sc = W.frame_scan(X)
            z.append(sc[0]["z"])
            R.append([sc[s]["ratio"] for s in (0, 1, 2)])
            ex.append(excess_ratio(sc))
        d, z, R = np.array(d), np.array(z), np.array(R)
        m = np.median(R, axis=0)
        print(f"{name}\n   old pair: dBIC>=10 in {np.mean(d >= 10):.2f}, <=-10 in {np.mean(d <= -10):.2f} | "
              f"new: z0>2 in {np.mean(z > 2):.2f}, z0<-2 in {np.mean(z < -2):.2f} | median R true/shift1/shift2 "
              f"{m[0]:.3f}/{m[1]:.3f}/{m[2]:.3f}, excess ratio {np.median(ex):.2f}  [{time.time() - t:.0f}s]")


if __name__ == "__main__":
    main()
