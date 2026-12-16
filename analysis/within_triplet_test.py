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
