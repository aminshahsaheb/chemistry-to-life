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
  cluhet : clustered errors AND heterogeneity: each read has its own probability tau_r ~ Beta(a, b)
        that a triplet is wrong; a wrong triplet has j wrong nt with probabilities (pi1, pi2, pi3).
        k = 4 (a, b, pi1, pi2). Nests `clu` (a, b -> infinity). Added after GPT's round-4 critique:
        the three simple models are not mutually exclusive mechanisms.
  ind_pos : independent errors, but each triplet position t has its own rate e_t.   k = T
  clu_pos : clustered errors with a position-specific triplet-error probability tau_t and a common
        (pi1, pi2, pi3).   k = T + 2. Added after GPT's round-12 review: the four models above pool all
        positions, so on data in which some positions are simply harder, `clu` can beat `ind` without any
        clustering. 'Clustering beyond position effects' is ind_pos vs clu_pos (use compare(..., models=ALL_MODELS)).
        Between-molecule heterogeneity (`het`) is NOT position-adjusted in this module (limitation, C-65).
Selection by BIC (and AIC). Same data, same likelihood scale (probability of the observed matrix).
BIC alone does not show that the winner is the true mechanism; also report the bootstrap interval
for m, the cross-validated log-likelihood and the parametric-bootstrap p-value (functions below).
Independence caveat: reads that share a PCR/UMI family are not independent molecules; pass `groups`
(library replicate or UMI family id) to the bootstrap and cross-validation functions.
"""
import math
import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy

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


def _bb_terms(a, b, S, n):
    """per-read log[B(a+S, b+n-S)/B(a,b)] via cumulative sums of logs.
    Stable for very large a, b (the independent-error limit); betaln loses precision there."""
    i = np.arange(n, dtype=float)
    cA = np.concatenate([[0.0], np.cumsum(np.log(a + i))])
    cB = np.concatenate([[0.0], np.cumsum(np.log(b + i))])
    cAB = np.concatenate([[0.0], np.cumsum(np.log(a + b + i))])
    Si = np.asarray(S).astype(int)
    return cA[Si] + cB[n - Si] - cAB[n]


def _bb_loglik(a, b, S, n):
    return float(_bb_terms(a, b, S, n).sum())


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


def _fit_beta_binomial(S, n):
    def nll(theta):
        a, b = np.exp(np.clip(theta, -10, 30))
        return -_bb_loglik(a, b, S, n)
    best = None
    for a0, b0 in ((1.0, 15.0), (2.0, 30.0), (0.5, 8.0), (50.0, 800.0)):
        r = minimize(nll, np.log([a0, b0]), method="Nelder-Mead",
                     options=dict(xatol=1e-6, fatol=1e-9, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    a, b = np.exp(np.clip(best.x, -10, 30))
    return float(a), float(b), float(-best.fun)


def fit_cluhet(counts):
    """Clustered + heterogeneous. The wrong-triplet pattern of a read has probability
    B(a+k, b+T-k)/B(a,b) * prod pi_j^{n_j}; pi is the pooled MLE, (a, b) maximise the beta-binomial part."""
    N, T = counts.shape
    K = (counts > 0).sum(axis=1)
    nj = np.array([(counts == j).sum() for j in (1, 2, 3)], dtype=float)
    pi = nj / nj.sum() if nj.sum() > 0 else np.array([1.0, 0.0, 0.0])
    ll_pi = float((nj[nj > 0] * np.log(pi[nj > 0])).sum())
    a, b, ll_bb = _fit_beta_binomial(K, T)
    m = float((pi * np.array([1, 2, 3])).sum())
    return dict(model="cluhet", k=4, ll=ll_pi + ll_bb,
                params=dict(a=a, b=b, mean_tau=a / (a + b), concentration=a + b,
                            pi=pi.tolist(), m=m))


def fit_ind_pos(counts):
    """Independent errors with ONE rate e_t per triplet t (binomial(3, e_t)); the three nucleotides of a triplet share
    that rate. k = T. NOT a per-nucleotide null: with different rates inside triplets it is misspecified and
    clu_pos can win on independent data (ledger C-84, C-86, X-36). Retired as the primary comparison in round 17."""
    N, T = counts.shape
    S = counts.sum(axis=0).astype(float)
    e = S / (3.0 * N)
    ll = _logC3(counts) + float((xlogy(S, e) + xlogy(3.0 * N - S, 1.0 - e)).sum())
    return dict(model="ind_pos", k=T, ll=float(ll), params=dict(e=e.tolist()))


def fit_clu_pos(counts):
    """Clustered errors with a position-specific triplet-error probability tau_t and a common split
    (pi1, pi2, pi3) of the number of wrong nt inside a wrong triplet. k = T + 2. Triplet-level rate differences are
    absorbed in both ind_pos and clu_pos; nucleotide-level differences inside a triplet are not (C-84, X-36).
    Not used for conclusions; see analysis/within_triplet_test.py and PREREG v0.2 section 5."""
    N, T = counts.shape
    n0 = (counts == 0).sum(axis=0).astype(float)
    tau = 1.0 - n0 / N
    nj = np.array([(counts == j).sum() for j in (1, 2, 3)], dtype=float)
    pi = nj / nj.sum() if nj.sum() > 0 else np.array([1.0, 0.0, 0.0])
    ll = float(xlogy(n0, 1.0 - tau).sum() + xlogy(N - n0, tau).sum() + xlogy(nj, pi).sum())
    m = float((pi * np.array([1, 2, 3])).sum())
    return dict(model="clu_pos", k=T + 2, ll=ll, params=dict(tau=tau.tolist(), pi=pi.tolist(), m=m))


FITTERS = {"ind": fit_ind, "clu": fit_clu, "het": fit_het, "cluhet": fit_cluhet,
           "ind_pos": fit_ind_pos, "clu_pos": fit_clu_pos}
BASE_MODELS = ("ind", "clu", "het", "cluhet")
ALL_MODELS = BASE_MODELS + ("ind_pos", "clu_pos")


def read_loglik(fit, counts):
    """Per-read log-likelihood of `counts` under a fitted model (same scale as fit['ll'])."""
    N, T = counts.shape
    P = fit["params"]
    if fit["model"] == "ind":
        e = P["e"]
        S = counts.sum(axis=1)
        return np.log(C3[counts]).sum(axis=1) + S * math.log(e) + (3 * T - S) * math.log1p(-e)
    if fit["model"] == "clu":
        pj = np.array([1 - P["tau"]] + [P["tau"] * x for x in P["pi"]])
        return np.log(np.maximum(pj, 1e-300))[counts].sum(axis=1)
    if fit["model"] == "het":
        return np.log(C3[counts]).sum(axis=1) + _bb_terms(P["a"], P["b"], counts.sum(axis=1), 3 * T)
    if fit["model"] == "cluhet":
        pi = np.maximum(np.array(P["pi"]), 1e-300)
        lp = np.concatenate([[0.0], np.log(pi)])[counts].sum(axis=1)
        return lp + _bb_terms(P["a"], P["b"], (counts > 0).sum(axis=1), T)
    if fit["model"] == "ind_pos":
        e = np.clip(np.array(P["e"]), 1e-12, 1 - 1e-12)
        return (np.log(C3[counts]).sum(axis=1) + (counts * np.log(e)).sum(axis=1)
                + ((3 - counts) * np.log1p(-e)).sum(axis=1))
    if fit["model"] == "clu_pos":
        tau = np.clip(np.array(P["tau"]), 1e-12, 1 - 1e-12)
        pi = np.maximum(np.array(P["pi"]), 1e-300)
        wrong = np.log(tau)[None, :] + np.concatenate([[0.0], np.log(pi)])[counts]
        return np.where(counts == 0, np.log1p(-tau)[None, :], wrong).sum(axis=1)
    raise ValueError(fit["model"])


def simulate_from(fit, N, T, rng):
    """Draw a count matrix from a fitted model (used by the parametric bootstrap)."""
    P = fit["params"]
    if fit["model"] == "ind":
        return rng.binomial(3, P["e"], size=(N, T))
    if fit["model"] == "het":
        return rng.binomial(3, rng.beta(P["a"], P["b"], size=N)[:, None], size=(N, T))
    if fit["model"] == "ind_pos":
        return rng.binomial(3, np.array(P["e"])[None, :], size=(N, T))
    if fit["model"] == "clu_pos":
        wrong = rng.random((N, T)) < np.array(P["tau"])[None, :]
        j = rng.choice([1, 2, 3], size=(N, T), p=np.array(P["pi"]) / np.sum(P["pi"]))
        return np.where(wrong, j, 0)
    if fit["model"] == "clu":
        tau = np.full((N, 1), P["tau"])
    else:
        tau = rng.beta(P["a"], P["b"], size=N)[:, None]
    wrong = rng.random((N, T)) < tau
    j = rng.choice([1, 2, 3], size=(N, T), p=np.array(P["pi"]) / np.sum(P["pi"]))
    return np.where(wrong, j, 0)


def bootstrap_m(counts, B=1000, seed=0, groups=None, weighting="reads"):
    """Percentile 95% interval for the measured m = mean number of wrong nt per wrong triplet.
    Resamples reads, or whole groups (library replicate / UMI family) when `groups` is given.

    weighting (only with groups): "reads" = a group contributes in proportion to its number of
    reads (estimand: error per read); "molecules" = every group contributes the mean of its reads,
    i.e. weight 1 (estimand: error per independent molecule; use this when groups are UMI or PCR
    families, because family size can be an artefact of amplification). The point estimate m uses
    the same weighting as the interval."""
    rng = np.random.default_rng(seed)
    N = counts.shape[0]
    if weighting not in ("reads", "molecules"):
        raise ValueError("weighting must be 'reads' or 'molecules'")
    per_read = np.stack([(counts == j).sum(axis=1) for j in (1, 2, 3)], axis=1).astype(float)
    if groups is None:
        units = per_read
    else:
        _, inv = np.unique(np.asarray(groups), return_inverse=True)
        if inv.max() + 1 < 2:
            raise ValueError("bootstrap_m: groups has a single id; there is nothing to resample. "
                             "Use groups=None for independent rows (e.g. a collapsed matrix) or give family ids.")
        units = np.zeros((inv.max() + 1, 3))
        np.add.at(units, inv, per_read)
        if weighting == "molecules":
            units = units / np.bincount(inv)[:, None]
    n_u = units.shape[0]
    ms = np.empty(B)
    w = np.array([1.0, 2.0, 3.0])
    for i in range(B):
        t = units[rng.integers(0, n_u, n_u)].sum(axis=0)
        ms[i] = (t @ w) / t.sum() if t.sum() > 0 else np.nan
    t0 = units.sum(axis=0)
    return dict(m=float((t0 @ w) / t0.sum()), lo=float(np.nanpercentile(ms, 2.5)),
                hi=float(np.nanpercentile(ms, 97.5)), B=B, n_units=int(n_u),
                resampled="groups" if groups is not None else "reads",
                weighting=weighting if groups is not None else "reads")


def cross_validate(counts, k=5, seed=0, groups=None, models=BASE_MODELS):
    """k-fold held-out log-likelihood. Folds are blocks of reads (or whole groups).
    Returns total held-out LL per model and, for each model, the paired difference to the best
    model with its standard error (a large |diff|/se favours the best model out of sample).
    With `groups` the standard error is computed from per-group sums of the differences, so reads of
    one family do not count as independent evidence; without `groups` reads are treated as independent."""
    rng = np.random.default_rng(seed)
    N = counts.shape[0]
    if groups is None:
        fold = rng.permutation(N) % k
    else:
        u, inv = np.unique(np.asarray(groups), return_inverse=True)
        if len(u) < k:
            raise ValueError(f"cross_validate: {len(u)} groups but k = {k} folds; leave-group-out is not "
                             "estimable. Lower k (at most the number of groups) or use groups=None on "
                             "independent rows (a collapsed matrix).")
        fold = (rng.permutation(len(u)) % k)[inv]
    held = {m: np.zeros(N) for m in models}
    for f in range(k):
        tr, te = counts[fold != f], counts[fold == f]
        for m in models:
            held[m][fold == f] = read_loglik(FITTERS[m](tr), te)
    tot = {m: float(held[m].sum()) for m in models}
    best = max(tot, key=tot.get)
    out = {}
    if groups is not None:
        _, inv = np.unique(np.asarray(groups), return_inverse=True)
    for m in models:
        d = held[m] - held[best]
        if m == best:
            se = 0.0
        elif groups is None:
            se = float(d.std(ddof=1) * math.sqrt(N))
        else:
            dg = np.bincount(inv, weights=d)
            se = float(dg.std(ddof=1) * math.sqrt(len(dg)))
        out[m] = dict(heldout_ll=tot[m], diff_to_best=float(d.sum()), se=se)
    return dict(best=best, models=out)


def make_family_ids(replicate_ids, umis):
    """Family id = (replicate, UMI), so that the same UMI string in two libraries does not merge
    two molecules into one family. Returns an integer id per read."""
    rep = np.asarray(replicate_ids).astype(str)
    umi = np.asarray(umis).astype(str)
    if len(rep) != len(umi):
        raise ValueError("replicate_ids and umis must have the same length")
    return np.unique(np.char.add(np.char.add(rep, "\x1f"), umi), return_inverse=True)[1]


def collapse_sensitivity(counts, families, seeds=range(20), null="ind", alt="clu"):
    """How much do m and DeltaBIC change with the random read kept per family? One row per seed:
    (seed, m, dbic = BIC(null) - BIC(alt), best model by BIC). Report the spread, not one seed."""
    rows = []
    for sd in seeds:
        C, _ = collapse_families(counts, families, seed=sd)
        fits = compare(C)
        fn, fa = FITTERS[null](C), FITTERS[alt](C)
        n = C.shape[0]
        rows.append(dict(seed=int(sd), m=bootstrap_m(C, B=2, seed=0)["m"],
                         dbic=float((fn["k"] - fa["k"]) * math.log(n) - 2 * (fn["ll"] - fa["ll"])),
                         best_bic=fits["best_bic"]))
    return rows


def collapse_families(counts, families, seed=0):
    """One read per family (chosen at random with a fixed seed): a molecule-level matrix.
    Primary analysis of gate 2 is run on this matrix; read-level analyses are sensitivity checks.
    Returns (collapsed counts, indices of the kept reads)."""
    fam = np.asarray(families)
    if len(fam) != counts.shape[0]:
        raise ValueError("families must have one id per read")
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(fam))
    _, first = np.unique(fam[order], return_index=True)
    keep = np.sort(order[first])
    return counts[keep], keep


def parametric_delta_bic(counts, null="het", alt="clu", B=100, seed=0, families=None):
    """Parametric bootstrap for 'alt beats null by this much': simulate from the fitted NULL model,
    refit both, and compare the observed BIC(null) - BIC(alt) (positive favours alt) with the
    simulated distribution. p = fraction of simulated values >= observed.

    families: optional array (one id per read) marking reads that are copies of ONE molecule (UMI
    or PCR family). Without it every read is treated as an independent molecule, which is
    anticonservative when duplicates exist (duplicates multiply the log-likelihood gain). With it,
    the null model is fitted on one read per family and each simulated molecule is copied to the
    observed family size, i.e. the worst case in which all reads of a family are identical. Do NOT
    pass library-replicate ids here: replicates are independent sets of molecules; analyse them
    separately instead.
    Returns also p_mc = (1 + #{sim >= obs}) / (B + 1), the Monte Carlo standard error p_se of p,
    and B and seed, to be reported with the result."""
    rng = np.random.default_rng(seed)
    N, T = counts.shape
    sizes, fit_data = None, counts
    if families is not None:
        fam = np.asarray(families)
        if len(fam) != N:
            raise ValueError("families must have one id per read")
        uniq, first, sizes = np.unique(fam, return_index=True, return_counts=True)
        fit_data = counts[np.sort(first)]
        sizes = sizes[np.argsort(first)]  # sizes in the same order as fit_data rows

    def dbic(x):
        fn, fa = FITTERS[null](x), FITTERS[alt](x)
        return (fn["k"] - fa["k"]) * math.log(N) - 2 * (fn["ll"] - fa["ll"])

    def draw(fit_null):
        if sizes is None:
            return simulate_from(fit_null, N, T, rng)
        return np.repeat(simulate_from(fit_null, len(sizes), T, rng), sizes, axis=0)

    obs = dbic(counts)
    fit_null = FITTERS[null](fit_data)
    sim = np.array([dbic(draw(fit_null)) for _ in range(B)])
    k = int((sim >= obs).sum())
    p = k / B
    return dict(observed=float(obs), null_mean=float(sim.mean()), null_q95=float(np.quantile(sim, 0.95)),
                p=float(p), p_mc=float((1 + k) / (B + 1)), p_se=float(math.sqrt(max(p * (1 - p), 1e-12) / B)),
                B=B, seed=seed)


def compare(counts, models=BASE_MODELS):
    """Fit and compare models (default: the four of rounds 1-10; pass models=ALL_MODELS to include the
    position-specific ind_pos and clu_pos, kept for reproducing ledger C-84; they are not the primary test of gate 2 any more, X-36)."""
    N = counts.shape[0]
    fits = [FITTERS[m](counts) for m in models]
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


def sim_ind_pos(rng, N, T=15, lo=0.01, hi=0.15):
    """Independent errors whose rate differs between triplet positions (hard and easy positions)."""
    return rng.binomial(3, np.linspace(lo, hi, T)[None, :], size=(N, T))


def sim_clu_pos(rng, N, T=15, lo=0.04, hi=0.25, pi=(0.80, 0.18, 0.02)):
    """Clustered errors on top of position-specific triplet-error probabilities."""
    tau = np.linspace(lo, hi, T)[None, :]
    wrong = rng.random((N, T)) < tau
    return np.where(wrong, rng.choice([1, 2, 3], size=(N, T), p=pi), 0)


def sim_het(rng, N, T=15, a=2.0, b=32.0):
    e = rng.beta(a, b, size=N)
    return rng.binomial(3, e[:, None], size=(N, T))


def sim_cluhet(rng, N, T=15, a=3.0, b=15.0, pi=(0.80, 0.18, 0.02)):
    tau = rng.beta(a, b, size=N)[:, None]
    wrong = rng.random((N, T)) < tau
    j = rng.choice([1, 2, 3], size=(N, T), p=pi)
    return np.where(wrong, j, 0)


def load_counts_tsv(path):
    """TSV/CSV with one read per row and T integer columns (mismatches per triplet)."""
    return np.loadtxt(path, dtype=int, delimiter=None)


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1:
        res = compare(load_counts_tsv(sys.argv[1]), models=ALL_MODELS)
        print(res["summary"], "best by BIC:", res["best_bic"])
        for f in res["fits"]:
            print(f"{f['model']:8s} k={f['k']} LL={f['ll']:.1f} AIC={f['aic']:.1f} BIC={f['bic']:.1f} {f['params']}")
    else:
        rng = np.random.default_rng(11)
        for name, gen in (("ind", sim_ind), ("clu", sim_clu), ("het", sim_het), ("ind_pos", sim_ind_pos), ("clu_pos", sim_clu_pos)):
            res = compare(gen(rng, 20000), models=ALL_MODELS)
            print(f"generated by {name}: best by BIC = {res['best_bic']}; perfect={res['summary']['perfect_fraction']:.3f}; "
                  f"nt fidelity={res['summary']['nt_fidelity']:.3f}")
