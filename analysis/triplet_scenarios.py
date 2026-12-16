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


def gen_hidden_profiles(rng, N, high=0.15, low=0.005, mid=0.0775, arrangement="alternating"):
    """GPT's round-18 scenario (ledger C-89): two hidden read classes with different POSITION profiles.
    Class A: seven triplets have rate `high` for all three nucleotides, seven `low`; class B the reverse;
    triplet 14 has `mid` in both. Within a class every nucleotide error is independent, and the pooled
    rate of every position is the same. GPT did not say which triplets are high; the published numbers
    (R0 1.86, R1 0.77, R2 0.75) are reproduced by arrangement 'alternating' (even triplets high in A).
    'contiguous' (triplets 0-6) and 'random' are my variants."""
    if arrangement == "alternating":
        hs = np.arange(0, 14, 2)
    elif arrangement == "contiguous":
        hs = np.arange(0, 7)
    else:
        hs = rng.choice(14, 7, replace=False)
    h = np.zeros(T, bool)
    h[hs] = True
    ra = np.where(h, high, low).astype(float)
    rb = np.where(~h, high, low).astype(float)
    ra[14] = rb[14] = mid
    cls = rng.random(N) < 0.5
    Pm = np.where(cls[:, None], np.repeat(ra, 3)[None, :], np.repeat(rb, 3)[None, :])
    return rng.random((N, P)) < Pm


def gen_triplet_phase(rng, N, phase=1, tau0=0.137, pi=(0.80, 0.18, 0.02), wt=(0.2, 0.3, 0.5), background=0.03):
    """Triplet-sized dependence whose blocks start at position `phase` (0, 1 or 2) instead of 0: a periodic
    pattern of period 3 that is not aligned with the registered frame. Positions outside full blocks err
    independently at rate `background`."""
    nb = (P - phase) // 3
    tau = np.clip(tau0 * np.exp(rng.normal(0, 0.3, nb)), 0, 0.9)[None, :]
    bad = rng.random((N, nb)) < tau
    m = rng.choice([1, 2, 3], size=(N, nb), p=list(pi))
    sc = np.log(np.array(wt))[None, None, :] + rng.gumbel(size=(N, nb, 3))
    rank = np.argsort(np.argsort(-sc, axis=2), axis=2)
    blk = ((rank < m[:, :, None]) & bad[:, :, None]).reshape(N, 3 * nb)
    X = rng.random((N, P)) < background
    X[:, phase:phase + 3 * nb] = blk
    return X


def gen_full_triplet(rng, N, frac=0.05, background=0.03):
    """A fraction of reads has one whole triplet wrong (a lost or duplicated triplet looks like this);
    every other error is independent at rate `background`."""
    X = rng.random((N, P)) < background
    hit = rng.random(N) < frac
    t = rng.integers(0, T, N)
    for j in range(3):
        X[np.arange(N)[hit], 3 * t[hit] + j] = True
    return X


def gen_triplet_mixture(rng, N, tau_lo=0.05, tau_hi=0.22, **kw):
    """Half of the reads cluster weakly, half strongly (two read classes with different triplet intensity)."""
    h = N // 2
    return np.vstack([gen_triplet(rng, h, tau0=tau_lo, **kw), gen_triplet(rng, N - h, tau0=tau_hi, **kw)])


def add_floor(rng, X, f):
    return X | (rng.random(X.shape) < f)


def triplet_counts(X):
    return X.reshape(len(X), T, 3).sum(axis=2)


def excess_ratio(scan):
    """E of PREREG section 5, or None (NOT ESTIMABLE) when both control frames are within 0.05 of 1 or below."""
    return W.contrast_E(scan)


def label_X(X):
    """Frame scan, cross-block spread and mechanical label of a boolean error matrix (15 triplets)."""
    blocks = [list(range(3 * i, 3 * i + 3)) for i in range(T)]
    sc = W.frame_scan(X)
    D = W.cross_spread(X, blocks)["D"]
    lab, info = W.pattern_label(sc, D)
    return sc, D, lab, info


def old_pair_dbic(X):
    r = Q.compare(triplet_counts(X), models=("ind_pos", "clu_pos"))
    b = {f["model"]: f["bic"] for f in r["fits"]}
    return b["ind_pos"] - b["clu_pos"]


def main(argv=None):
    from collections import Counter
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--N", type=int, default=50000)
    ap.add_argument("--K", type=int, default=6, help="replicates per scenario")
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--no-old-pair", action="store_true", help="skip the retired ind_pos vs clu_pos pair")
    a = ap.parse_args(argv)
    rng = np.random.default_rng(a.seed)
    N = a.N
    scen = [("1 independent, rates constant inside triplets", lambda: gen_independent(rng, N, rates45(rng, "const"))),
            ("2 independent, rates differ inside triplets (wobble)", lambda: gen_independent(rng, N, rates45(rng, "wobble"))),
            ("3 independent, constant rates + read heterogeneity (gamma 4)", lambda: gen_independent(rng, N, rates45(rng, "const"), 4.0)),
            ("4 independent, wobble + read heterogeneity (gamma 4)", lambda: gen_independent(rng, N, rates45(rng, "wobble"), 4.0)),
            ("5 independent, wobble + strong read heterogeneity (gamma 1.5)", lambda: gen_independent(rng, N, rates45(rng, "wobble"), 1.5)),
            ("6 TRIPLET clustering", lambda: gen_triplet(rng, N)),
            ("7 triplet clustering + read heterogeneity (gamma 4)", lambda: gen_triplet(rng, N, read_shape=4.0)),
            ("8 generic PROXIMITY dependence", lambda: gen_proximity(rng, N)),
            ("9 HIDDEN read classes, alternating high triplets (GPT)", lambda: gen_hidden_profiles(rng, N)),
            ("10 hidden read classes, contiguous high triplets", lambda: gen_hidden_profiles(rng, N, arrangement="contiguous")),
            ("11 hidden read classes, random high triplets", lambda: gen_hidden_profiles(rng, N, arrangement="random")),
            ("12 triplet dependence, frame shifted by 1", lambda: gen_triplet_phase(rng, N, 1)),
            ("13 triplet dependence, frame shifted by 2", lambda: gen_triplet_phase(rng, N, 2)),
            ("14 whole triplet wrong in 5 % of reads", lambda: gen_full_triplet(rng, N, 0.05)),
            ("15 triplet clustering, two classes weak / strong", lambda: gen_triplet_mixture(rng, N)),
            ("16 triplet clustering OR hidden classes (high 0.09 / low 0.01)", lambda: gen_triplet(rng, N) | gen_hidden_profiles(rng, N, 0.09, 0.01, 0.05))]
    for name, g in scen:
        t = time.time()
        R, Gs, Ds, labs, d = [], [], [], Counter(), []
        for _ in range(a.K):
            X = g()
            sc, D, lab, info = label_X(X)
            R.append([sc[s]["ratio"] for s in (0, 1, 2)])
            Ds.append(D)
            Gs.append(info["G"] if info["G"] is not None else np.nan)
            labs[lab] += 1
            if not a.no_old_pair:
                d.append(old_pair_dbic(X))
        m = np.median(np.array(R), axis=0)
        old = "" if a.no_old_pair else f" | retired pair dBIC>=10 in {np.mean(np.array(d) >= 10):.2f}"
        top = "; ".join(f"{k} ({v}/{a.K})" for k, v in labs.most_common())
        print(f"{name}\n   R0/R1/R2 {m[0]:.2f}/{m[1]:.2f}/{m[2]:.2f}  D {np.median(Ds):.3f}  G {('n/a' if np.all(np.isnan(Gs)) else format(np.nanmedian(Gs), '.2f'))}{old}  [{time.time() - t:.0f}s]\n   label: {top}")


if __name__ == "__main__":
    main()
