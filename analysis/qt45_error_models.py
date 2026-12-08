"""Compare three error models on per-read, per-triplet mismatch counts.

Purpose: decide whether the triplet-clustering hypothesis (m ~ 1.29 wrong nt per wrong triplet,
fitted to the QT45 (-) numbers) is supported by read-level data, versus independent per-nt errors
or heterogeneity between molecules. STATUS: validated on SYNTHETIC data only. It has NOT been run on
the real QT45 sequencing data (Dryad 10.5061/dryad.6hdr7sr9n), which this project has not accessed.

Input: integer matrix `counts` of shape (N reads, T triplet positions), entries 0..3 = number of
mismatched nucleotides inside that triplet, for full-length reads aligned to the intended product.

Models (nt-level errors inside T*3 positions):
  ind : every nt wrong with probability e, independently.              k = 1 parameter
  clu : each triplet is wrong with probability tau; given wrong, it has j in {1,2,3} wrong nt
        with probabilities (pi1, pi2, pi3). m = pi1 + 2 pi2 + 3 pi3 is then MEASURED.   k = 3
  het : each read has its own nt error rate e_r ~ Beta(a, b), nt independent given e_r.  k = 2
Selection by BIC (and AIC). Same data, same likelihood scale (per-read count vectors).
"""
import math
import numpy as np
from scipy.optimize import minimize

C3 = np.array([1.0, 3.0, 3.0, 1.0])  # binomial(3, j) coefficients


def _logC3(counts):
    return np.log(C3[counts]).sum()


def fit_ind(counts):
    N, T = counts.shape
    e = counts.sum() / (3.0 * N * T)
    ll = _logC3(counts) + counts.sum() * math.log(e) + (3.0 * N * T - counts.sum()) * math.log1p(-e)
    return dict(model="ind", k=1, ll=float(ll), params=dict(e=float(e)))


def fit_clu(counts):
    N, T = counts.shape
    n_tot = counts.size
    freq = np.array([(counts == j).sum() for j in range(4)], dtype=float)
    p = freq / n_tot                      # MLE of the categorical (0,1,2,3) with shared tau,pi
    ll = float((freq[freq > 0] * np.log(p[freq > 0])).sum())
    tau = 1 - p[0]
    pi = p[1:] / tau if tau > 0 else np.array([1, 0, 0.0])
    m = float((pi * np.array([1, 2, 3])).sum())
    return dict(model="clu", k=3, ll=ll, params=dict(tau=float(tau), pi=pi.tolist(), m=m))


def _bb_loglik(a, b, S, n):
    """sum over reads of log[B(a+S, b+n-S)/B(a,b)] via cumulative sums of logs.
    Stable for very large a, b (the independent-error limit); betaln loses precision there."""
    i = np.arange(n, dtype=float)
    cA = np.concatenate([[0.0], np.cumsum(np.log(a + i))])
    cB = np.concatenate([[0.0], np.cumsum(np.log(b + i))])
    cAB = np.concatenate([[0.0], np.cumsum(np.log(a + b + i))])
    Si = S.astype(int)
    return float((cA[Si] + cB[n - Si] - cAB[n]).sum())


def fit_het(counts):
    N, T = counts.shape
    S = counts.sum(axis=1)
    n = 3 * T
    const = _logC3(counts)

    def nll(theta):
        a, b = np.exp(np.clip(theta, -10, 30))
        return -(const + _bb_loglik(a, b, S, n))

    best = None
    for a0, b0 in ((1.0, 15.0), (2.0, 30.0), (0.5, 8.0), (50.0, 800.0)):
        r = minimize(nll, np.log([a0, b0]), method="Nelder-Mead",
                     options=dict(xatol=1e-6, fatol=1e-9, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    a, b = np.exp(np.clip(best.x, -10, 30))
    return dict(model="het", k=2, ll=float(-best.fun),
                params=dict(a=float(a), b=float(b), mean_e=float(a / (a + b)), concentration=float(a + b)))


def compare(counts):
    N = counts.shape[0]
    fits = [fit_ind(counts), fit_clu(counts), fit_het(counts)]
    for f in fits:
        f["aic"] = 2 * f["k"] - 2 * f["ll"]
        f["bic"] = f["k"] * math.log(N) - 2 * f["ll"]
    summary = dict(N=N, perfect_fraction=float((counts.sum(axis=1) == 0).mean()),
                   nt_fidelity=float(1 - counts.sum() / (3.0 * counts.size)))
    return dict(summary=summary, fits=fits, best_bic=min(fits, key=lambda f: f["bic"])["model"])


# ---- synthetic generators (for validation) ----
def sim_ind(rng, N, T=15, e=0.059):
    return rng.binomial(3, e, size=(N, T))


def sim_clu(rng, N, T=15, tau=0.137, pi=(0.80, 0.18, 0.02)):
    wrong = rng.random((N, T)) < tau
    j = rng.choice([1, 2, 3], size=(N, T), p=pi)
    return np.where(wrong, j, 0)


def sim_het(rng, N, T=15, a=2.0, b=32.0):
    e = rng.beta(a, b, size=N)
    return rng.binomial(3, e[:, None], size=(N, T))


def load_counts_tsv(path):
    """TSV/CSV with one read per row and T integer columns (mismatches per triplet)."""
    return np.loadtxt(path, dtype=int, delimiter=None)


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1:
        res = compare(load_counts_tsv(sys.argv[1]))
        print(res["summary"], "best by BIC:", res["best_bic"])
        for f in res["fits"]:
            print(f"{f['model']:4s} k={f['k']} LL={f['ll']:.1f} AIC={f['aic']:.1f} BIC={f['bic']:.1f} {f['params']}")
    else:
        rng = np.random.default_rng(11)
        for name, gen in (("ind", sim_ind), ("clu", sim_clu), ("het", sim_het)):
            res = compare(gen(rng, 20000))
            print(f"generated by {name}: best by BIC = {res['best_bic']}; perfect={res['summary']['perfect_fraction']:.3f}; "
                  f"nt fidelity={res['summary']['nt_fidelity']:.3f}")
