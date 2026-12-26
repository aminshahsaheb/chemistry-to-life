"""Conditional within-block error co-occurrence test (read-weighted, exploratory).

Question it answers: given each read's TOTAL number of errors k_r and the pooled error rate of every one
of the 45 positions, do errors fall into the same triplet more often than chance would put them there?

Null (conditional Bernoulli): the error set S_r of read r is a uniformly weighted k_r-subset of the 45
positions, P(S | |S| = k) proportional to prod_{j in S} w_j with w_j = q_j / (1 - q_j), q_j = pooled
error rate of position j. This is the law of independent per-position errors CONDITIONED on the number of
errors in the read. Two consequences:
  * per-position rate differences, including differences between the three positions of one triplet
    (the thing that fooled ind_pos vs clu_pos, see ledger C-84), are part of the null;
  * read-to-read differences in the overall error level are part of the null too, because k_r is held
    fixed per read.
Statistic: T_r = number of within-block error pairs, sum over blocks b of C(c_rb, 2), c_rb = errors of read
r inside block b. Under the null the mean and variance of T_r given k_r are computed EXACTLY by dynamic
programming over blocks (no simulation). Reads are independent given their k_r, so the total has mean
sum E_k and variance sum V_k. The reported z uses a normal approximation of the total and assumes the
READS are independent molecules; with duplicated molecules it is anticonservative and must be labelled so.

Control: the same statistic for blocks shifted by one and by two positions (blocks that straddle the
triplet boundaries). Triplet-specific dependence raises the ratio observed/expected most in the true
frame; generic proximity dependence raises it about equally in all frames.

Also here: an exact sampler of the conditional law (needed by the haplotype-recurrence null), because
successive weighted sampling (numpy choice without replacement) is NOT this law (ledger C-83).
"""
import math

import numpy as np


def elementary_symmetric(w, kmax):
    """e_0..e_kmax of the weights w (e_k = sum over k-subsets of the product of weights)."""
    e = np.zeros(kmax + 1)
    e[0] = 1.0
    for x in np.asarray(w, dtype=float):
        e[1:] = e[1:] + x * e[:-1]
    return e


def position_weights(X, clip=(1e-6, 0.999)):
    """w_j = q_j/(1-q_j) from the pooled per-position error rates of the boolean matrix X (N x P)."""
    q = np.clip(np.asarray(X, dtype=float).mean(axis=0), *clip)
    return q / (1.0 - q)


def make_blocks(P=45, segments=None, size=3, shift=0):
    """Blocks of `size` consecutive positions inside each segment (start, stop), starting `shift` positions
    in; every position not in a full block becomes a singleton block. Default: one segment 0..P."""
    segments = segments or [(0, P)]
    blocks, used = [], set()
    for a, b in segments:
        i = a + shift
        while i + size <= b:
            blocks.append(list(range(i, i + size)))
            used.update(range(i, i + size))
            i += size
    blocks += [[j] for j in range(P) if j not in used]
    return sorted(blocks, key=lambda x: x[0])


def block_pair_moments(w, blocks, kmax):
    """Exact E_k and V_k of T = sum_b C(c_b, 2) under the conditional-Bernoulli null, for k = 0..kmax."""
    w = np.asarray(w, dtype=float)
    tmax = sum(len(b) * (len(b) - 1) // 2 for b in blocks)
    D = np.zeros((kmax + 1, tmax + 1))
    D[0, 0] = 1.0
    for b in blocks:
        e = elementary_symmetric(w[b], len(b))
        new = np.zeros_like(D)
        for c in range(len(b) + 1):
            t = c * (c - 1) // 2
            if e[c] == 0.0 or c > kmax:
                continue
            new[c:, t:] += e[c] * D[: kmax + 1 - c, : tmax + 1 - t]
        D = new
    tot = D.sum(axis=1)
    tau = np.arange(tmax + 1, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        Ek = np.where(tot > 0, (D * tau).sum(axis=1) / tot, 0.0)
        E2 = np.where(tot > 0, (D * tau ** 2).sum(axis=1) / tot, 0.0)
    return Ek, np.maximum(E2 - Ek ** 2, 0.0)


def observed_pairs(X, blocks):
    """Per-read number of within-block error pairs."""
    X = np.asarray(X, dtype=bool)
    T = np.zeros(X.shape[0])
    for b in blocks:
        if len(b) > 1:
            c = X[:, b].sum(axis=1)
            T += c * (c - 1) / 2.0
    return T


def conditional_pair_test(X, blocks, w=None):
    """Observed vs expected within-block error pairs given each read's error count.
    Returns dict(observed, expected, variance, ratio, ratio_null_se, z, n_reads, n_reads_k2)."""
    X = np.asarray(X, dtype=bool)
    w = position_weights(X) if w is None else np.asarray(w, dtype=float)
    k = X.sum(axis=1)
    kmax = int(k.max()) if len(k) else 0
    Ek, Vk = block_pair_moments(w, blocks, kmax)
    n_k = np.bincount(k, minlength=kmax + 1).astype(float)
    obs = float(observed_pairs(X, blocks).sum())
    exp = float((n_k * Ek).sum())
    var = float((n_k * Vk).sum())
    return dict(observed=obs, expected=exp, variance=var,
                ratio=(obs / exp if exp > 0 else float("nan")),
                ratio_null_se=(math.sqrt(var) / exp if exp > 0 else float("nan")),
                z=((obs - exp) / math.sqrt(var) if var > 0 else float("nan")),
                n_reads=int(len(k)), n_reads_k2=int((k >= 2).sum()))


def frame_scan(X, segments=None, size=3, shifts=(0, 1, 2)):
    """The pair test for the true frame (shift 0) and the shifted control frames."""
    P = X.shape[1]
    w = position_weights(X)
    return {s: conditional_pair_test(X, make_blocks(P, segments, size, s), w) for s in shifts}


def sample_conditional_bernoulli(w, k, rng):
    """Exact draws of k-subsets with P(S) proportional to prod_{j in S} w_j, one per entry of k.
    Returns a boolean matrix (len(k) x len(w)). Backward recursion with elementary symmetric
    polynomials: P(include j | r left among 1..j) = w_j e_{r-1}(w_1..w_{j-1}) / e_r(w_1..w_j)."""
    w = np.asarray(w, dtype=float)
    k = np.asarray(k, dtype=int)
    P, kmax = len(w), int(k.max())
    E = np.zeros((P + 1, kmax + 1))          # E[j, r] = e_r(w_1..w_j)
    E[:, 0] = 1.0
    for j in range(1, P + 1):
        E[j, 1:] = E[j - 1, 1:] + w[j - 1] * E[j - 1, :-1]
    if np.any(k > P):
        raise ValueError("k larger than the number of positions")
    out = np.zeros((len(k), P), dtype=bool)
    r = k.copy()
    for j in range(P, 0, -1):
        rj = np.clip(r, 0, kmax)
        den = E[j, rj]
        num = w[j - 1] * E[j - 1, np.clip(rj - 1, 0, kmax)]
        with np.errstate(divide="ignore", invalid="ignore"):
            p = np.where((r > 0) & (den > 0), num / den, 0.0)
        take = rng.random(len(k)) < p
        out[:, j - 1] = take
        r = r - take
    return out


# ---- cross-block diagnostic (round 18, ledger C-89, C-90) ----
def pair_inclusion_probabilities(w, kmax):
    """pi[k, i, j] = P(i and j both in the error set | |S| = k) under the conditional-Bernoulli null,
    for k = 0..kmax (zero for k < 2 and for i = j)."""
    w = np.asarray(w, dtype=float)
    P = len(w)
    pi = np.zeros((kmax + 1, P, P))
    if kmax < 2:
        return pi
    ek = elementary_symmetric(w, kmax)
    i, j = np.triu_indices(P, 1)
    # e_0..e_(kmax-2) of the weights without i and j, for every pair at once: the recursion of elementary_symmetric,
    # in the same order, with a factor 0 for the two weights of the pair (round 30; bit-identical, and tested)
    rest = np.zeros((len(i), kmax - 1))
    rest[:, 0] = 1.0
    for m in range(P):
        rest[:, 1:] = rest[:, 1:] + np.where((i == m) | (j == m), 0.0, w[m])[:, None] * rest[:, :-1]
    for k in range(2, kmax + 1):
        if ek[k] > 0:
            pi[k, i, j] = pi[k, j, i] = w[i] * w[j] * rest[:, k - 2] / ek[k]
    return pi


def _expected_cross(pi, n_k, blocks):
    """Exact expected cross-block pair counts E_ab = sum_k n_k * sum_(i in a, j in b) pi_k[i, j]."""
    B = len(blocks)
    idx = [np.asarray(b) for b in blocks]
    Pm = (np.asarray(n_k, float)[:, None, None] * pi).sum(axis=0)
    return np.array([[Pm[np.ix_(idx[a], idx[b])].sum() if a != b else 0.0 for b in range(B)] for a in range(B)])


def cross_block_ratios(X, blocks, w=None, pi=None):
    """O/E of error pairs for every pair of DIFFERENT blocks (rows and columns follow `blocks`), exact E.
    Returns dict(ratio, observed, expected, pi) where pi can be reused for null draws."""
    X = np.asarray(X, dtype=bool)
    w = position_weights(X) if w is None else np.asarray(w, dtype=float)
    k = X.sum(axis=1)
    kmax = int(k.max())
    if pi is None:
        pi = pair_inclusion_probabilities(w, kmax)
    n_k = np.bincount(k, minlength=kmax + 1).astype(float)
    B = len(blocks)
    idx = [np.asarray(b) for b in blocks]
    E = _expected_cross(pi, n_k, blocks)
    C = np.stack([X[:, b].sum(axis=1) for b in idx], axis=1).astype(float)
    O = C.T @ C
    np.fill_diagonal(O, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(E > 0, O / E, np.nan)
    return dict(ratio=R, observed=O, expected=E, pi=pi)


# Geometry of the registered 45-nt window (0-based positions). (-): 15 triplets. (+): 7 triplets (0-20), the
# hexamer AUUGAU (21-26, six positions, reported separately) and 6 triplets (27-44): 13 triplets, 78 pairs.
MINUS_BLOCKS = [list(range(3 * i, 3 * i + 3)) for i in range(15)]

# (+) strand, v0.5 (GPT round 19, ledger C-106, X-44): the triplet statistics use ONLY the 39 triplet positions.
# The hexamer is taken out of the matrix BEFORE anything is computed (rates q_j, weights, k_r, null draws),
# because errors in the hexamer change k_r and therefore the null of the triplets. It gets its own report.
PLUS_COLUMNS = list(range(0, 21)) + list(range(27, 45))
HEXAMER_COLUMNS = list(range(21, 27))
PLUS39_SEGMENTS = [(0, 21), (21, 39)]       # in the 39-column matrix; the join is a boundary for shifted frames
PLUS39_BLOCKS = [list(range(3 * i, 3 * i + 3)) for i in range(13)]


def plus_matrix(X):
    """Split a 45-column error matrix of the (+) strand into (triplet matrix with 39 columns, hexamer matrix with 6)."""
    X = np.asarray(X, dtype=bool)
    if X.ndim != 2 or X.shape[1] != 45:
        raise ValueError("the (+) window has 45 positions")
    return X[:, PLUS_COLUMNS], X[:, HEXAMER_COLUMNS]


def hexamer_report(Xh):
    """Descriptive report of the six hexamer positions (no null that conditions on the triplets): error rate per
    position, observed and independence-expected distribution of the number of errors among the six (Poisson
    binomial with the observed rates), variance ratio observed / independent, and for every pair of positions
    O / E with E = N q_i q_j. Nothing here is used by the triplet statistics."""
    Xh = np.asarray(Xh, dtype=bool)
    N, m = Xh.shape
    q = Xh.mean(axis=0)
    obs = np.bincount(Xh.sum(axis=1), minlength=m + 1).astype(float)
    pb = np.zeros(m + 1)
    pb[0] = 1.0
    for x in q:
        pb[1:] = pb[1:] * (1 - x) + pb[:-1] * x
        pb[0] *= 1 - x
    k = Xh.sum(axis=1)
    var_ind = float((q * (1 - q)).sum())
    pairs = {}
    for i in range(m):
        for j in range(i + 1, m):
            e = N * q[i] * q[j]
            pairs[(i, j)] = (float((Xh[:, i] & Xh[:, j]).sum() / e) if e > 0 else float("nan"))
    return dict(n_reads=N, rate=q, observed_counts=obs, expected_counts=N * pb,
                var_ratio=(float(k.var()) / var_ind if var_ind > 0 else float("nan")), pair_ratios=pairs)


# LEGACY (v0.4): 45-column geometry. It keeps the hexamer in k_r and in the null and therefore leaks it into the
# triplet statistics (C-106). Only for reproducing C-103; never for a (+) analysis.
PLUS_SEGMENTS = [(0, 21), (27, 45)]
PLUS_BLOCKS = [list(range(3 * i, 3 * i + 3)) for i in list(range(0, 7)) + list(range(9, 15))]


def _spread(O, E, pseudo=0.5):
    """D and bookkeeping from observed and expected cross-block pair counts (all pairs of different blocks).
    D = standard deviation of log((O + pseudo) / (E + pseudo)): a pair with O = 0 stays in (ledger C-101, GPT
    round 19); a pair with E = 0 has no expectation and is left out but counted. D_drop0 is the v0.3 statistic
    (pairs with O = 0 dropped), kept only to reproduce C-90."""
    iu = np.triu_indices(O.shape[0], 1)
    o, e = O[iu], E[iu]
    ok = e > 0
    out = dict(n_pairs=int(len(o)), n_zero_E=int((~ok).sum()), n_zero_O=int((o[ok] == 0).sum()))
    out["D"] = float(np.std(np.log((o[ok] + pseudo) / (e[ok] + pseudo)))) if ok.sum() > 2 else float("nan")
    r = o[ok] / e[ok]
    pos = r > 0
    out["D_drop0"] = float(np.std(np.log(r[pos]))) if pos.sum() > 2 else float("nan")
    out["mean_ratio"] = float(np.mean(r[pos])) if pos.any() else float("nan")
    return out


def _block_counts(X, blocks):
    C = np.stack([np.asarray(X)[:, b].sum(axis=1) for b in blocks], axis=1).astype(float)
    O = C.T @ C
    np.fill_diagonal(O, 0.0)
    return O


def cross_spread(X, blocks, w=None, pi=None, pseudo=0.5):
    """Cross-block spread D of PREREG section 5 (pseudocount version, no pair with O = 0 dropped) with the
    number of pairs, pairs with O = 0 and pairs with E = 0 (always reported, GPT round 19), and the v0.3
    statistic D_drop0. Returns the dict of `_spread` plus `pi` (reusable for null draws)."""
    res = cross_block_ratios(X, blocks, w, pi)
    out = _spread(res["observed"], res["expected"], pseudo)
    out["pi"] = res["pi"]
    return out


def cross_structure(X, blocks, B=1000, seed=0, pseudo=0.5, refit=False):
    """D of the data against its own null: B exact conditional draws (each read keeps its number of errors, the
    pooled position rates are those of the data), D computed the same way on every draw. Reports the observed
    D, the null mean, standard deviation and 97.5th percentile, their ratio and the number of draws at or
    above the observed D. The null contains the sampling noise of sparse pair counts, which a fixed threshold on
    G does not (GPT round 19: D, and G = D / (R0 - 1), depend on the error rate and on N). Descriptive, no
    p-value is used for a conclusion. Only reads with at least two errors are drawn (the others cannot contribute to a pair), so the cost
    falls with the error rate: seconds for B = 1000 at 50,000 reads and rate 0.005.
    If no read has two or more errors no pair can be counted: the null is not drawn and the result carries
    `estimable=False` with the null entries None (NOT ESTIMABLE, GPT round 22) instead of failing."""
    X = np.asarray(X, dtype=bool)
    w = position_weights(X)
    k = X.sum(axis=1)
    res = cross_block_ratios(X, blocks, w)
    obs = _spread(res["observed"], res["expected"], pseudo)
    rng = np.random.default_rng(seed)
    k2 = k[k >= 2]       # a read with fewer than two errors adds nothing to any cross-block pair count (v0.5 speed-up)
    if len(k2) == 0:
        return dict(D=obs["D"], D_drop0=obs["D_drop0"], mean_ratio=obs["mean_ratio"], n_pairs=obs["n_pairs"],
                    n_zero_O=obs["n_zero_O"], n_zero_E=obs["n_zero_E"], null_mean=None, null_sd=None, null_p975=None,
                    null_max=None, ratio_to_null=None, n_null_at_or_above=None, B=B, seed=seed, refit=bool(refit),
                    estimable=False)
    if not refit:
        null = np.array([_spread(_block_counts(sample_conditional_bernoulli(w, k2, rng), blocks), res["expected"], pseudo)["D"]
                         for _ in range(B)])
    else:
        # v0.5: every draw refits the pooled position rates and recomputes E from its own rates, exactly as the
        # observed D was computed from the observed rates (ledger C-107: with fixed fitted rates D / null mean is
        # about 0.93 at rate 0.02 and 0.88 at rate 0.05 for independent errors, with refitting about 0.99).
        N, kmax = len(k), int(k.max())
        n_k = np.bincount(k, minlength=kmax + 1).astype(float)
        n1 = int((k == 1).sum())
        vals = []
        for _ in range(B):
            Y2 = sample_conditional_bernoulli(w, k2, rng)
            cnt = Y2.sum(axis=0).astype(float)
            if n1:
                cnt += rng.multinomial(n1, w / w.sum())      # a read with one error: the position is drawn with weight w
            q = np.clip(cnt / N, 1e-6, 0.999)
            w_d = q / (1.0 - q)
            E_d = _expected_cross(pair_inclusion_probabilities(w_d, kmax), n_k, blocks)
            vals.append(_spread(_block_counts(Y2, blocks), E_d, pseudo)["D"])
        null = np.array(vals)
    return dict(D=obs["D"], D_drop0=obs["D_drop0"], mean_ratio=obs["mean_ratio"], n_pairs=obs["n_pairs"],
                n_zero_O=obs["n_zero_O"], n_zero_E=obs["n_zero_E"], null_mean=float(np.nanmean(null)),
                null_sd=float(np.nanstd(null)), null_p975=float(np.nanquantile(null, 0.975)),
                null_max=float(np.nanmax(null)), ratio_to_null=float(obs["D"] / np.nanmean(null)),
                n_null_at_or_above=int(np.sum(null >= obs["D"])), B=B, seed=seed, refit=bool(refit), estimable=True)


def descriptive_report(X, blocks=None, segments=None, B=0, seed=0, geometry=None):
    """Numbers of PREREG section 5 for one error matrix, with NO label: R0, R1, R2, null standard errors
    are in `scan`; E (None = NOT ESTIMABLE); D with its bookkeeping; G = D / (R0 - 1) when R0 > 1 (descriptive
    only); D against its own null when B > 0, reported with BOTH nulls: `null_refit` (the reference of PREREG v0.5:
    every draw refits the pooled rates) and `null_fixed` (rates fixed at the fitted values); `null` is an alias of
    `null_refit` (GPT round 22: the fixed-rate null alone is biased low, C-107). `blocks` and `segments` default to
    the (-) geometry.
    geometry="plus": X has 45 columns; the hexamer is removed first (v0.5), the triplet statistics are computed
    on the 39 triplet columns and the hexamer gets its own `hexamer` entry."""
    hexa = None
    if geometry == "plus":
        X, Xh = plus_matrix(X)
        blocks, segments, hexa = PLUS39_BLOCKS, PLUS39_SEGMENTS, hexamer_report(Xh)
    elif geometry not in (None, "minus"):
        raise ValueError("geometry is None, 'minus' or 'plus'")
    blocks = MINUS_BLOCKS if blocks is None else blocks
    scan = frame_scan(X, segments=segments)
    r0 = scan[0]["ratio"]
    sp = cross_spread(X, blocks)
    rep = dict(R0=r0, R1=scan[1]["ratio"], R2=scan[2]["ratio"], E=contrast_E(scan), D=sp["D"], D_drop0=sp["D_drop0"],
               n_pairs=sp["n_pairs"], n_zero_O=sp["n_zero_O"], n_zero_E=sp["n_zero_E"],
               G=(sp["D"] / (r0 - 1.0) if r0 > 1.0 else None), scan=scan)
    if B:
        rep["null_refit"] = cross_structure(X, blocks, B=B, seed=seed, refit=True)
        rep["null_fixed"] = cross_structure(X, blocks, B=B, seed=seed, refit=False)
        rep["null"] = rep["null_refit"]
    if hexa is not None:
        rep["hexamer"] = hexa
    return rep


# ---- PROPOSED pattern labels (PREREG v0.3 section 5). INACTIVE in v0.4: not used until the calibration of
# D and G against their null is finished (GPT round 19, ledger C-99 to C-103). Thresholds are OPEN. ----
LABELS_ACTIVE = False
LABEL_THRESHOLDS = dict(r0_min=1.15, e_triplet=1.6, e_proximity=1.15, e_shifted=0.85, g_structured=0.5, g_homogeneous=0.2, e_floor=0.05)


def contrast_E(scan, floor=0.05):
    """E = (R0 - 1) / (max(R1, R2) - 1), or None (NOT ESTIMABLE) when max(R1, R2) - 1 < floor: with both
    control frames at or below 1 there is no excess to compare against and a floored denominator would
    only manufacture a huge E (GPT round 18)."""
    m = max(scan[1]["ratio"], scan[2]["ratio"]) - 1.0
    return (scan[0]["ratio"] - 1.0) / m if m >= floor else None


def pattern_label(scan, D, thr=None):
    """Descriptive label from the frame scan (R0, R1, R2) and the cross-block spread D.
    G = D / (R0 - 1): about 1 when the excess is carried by structure between blocks (read classes with
    different position profiles), at most 0.1 for triplet-aligned dependence in my scenarios."""
    t = {**LABEL_THRESHOLDS, **(thr or {})}
    r0, r1, r2 = (scan[s]["ratio"] for s in (0, 1, 2))
    if not r0 >= t["r0_min"]:
        return "no interpretable excess", dict(E=None, G=None)
    G = D / (r0 - 1.0)
    E = contrast_E(scan, t["e_floor"])
    info = dict(E=E, G=G)
    if E is not None and E < t["e_shifted"]:
        return "excess strongest in a shifted frame (frame or period-3 phase uncertain)", info
    if G >= t["g_structured"]:
        return "excess with cross-block structure (read classes or other non-exchangeable structure)", info
    if E is None:
        return "excess; frame contrast not estimable", info
    if G <= t["g_homogeneous"] and E >= t["e_triplet"]:
        return "triplet-frame co-occurrence pattern with homogeneous cross-block ratios", info
    if G <= t["g_homogeneous"] and E <= t["e_proximity"]:
        return "co-occurrence pattern without triplet-frame contrast (proximity-like)", info
    return "mixed / undetermined", info
