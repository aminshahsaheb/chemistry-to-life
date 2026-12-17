#!/usr/bin/env python3
"""Independent implementation of the conditional-Bernoulli refit D null.

Uses NumPy only. Does not import the chemistry-to-life repository.
The weighted fixed-k sampler uses exact rejection sampling:
1. propose a uniform k-subset of positions;
2. accept with product(w_j) / max(w)^k.
Accepted subsets therefore have probability proportional to product(w_j), exactly.
"""
from __future__ import annotations
import argparse, json, time
import numpy as np

P = 45
T = 15
BLOCKS = [np.arange(3*t, 3*t+3) for t in range(T)]


def elem_sym(w: np.ndarray, kmax: int) -> np.ndarray:
    e = np.zeros(kmax + 1, dtype=float)
    e[0] = 1.0
    for x in w:
        e[1:] += x * e[:-1]
    return e


def pair_expectations(w: np.ndarray, nk: np.ndarray) -> np.ndarray:
    """Return expected O_ab matrix, using exact pair-inclusion probabilities."""
    p = len(w)
    kmax = len(nk) - 1
    # Common scaling leaves every conditional fixed-k law unchanged and avoids overflow.
    w = np.asarray(w, float) / np.max(w)
    ek = elem_sym(w, kmax)
    pos_pair_exp = np.zeros((p, p), dtype=float)
    for i in range(p):
        # Polynomial for all sites except i.
        fi = elem_sym(np.delete(w, i), max(kmax - 1, 0))
        for j in range(i + 1, p):
            # Remove j by polynomial division: g_m = f_m - w_j*g_(m-1).
            g = np.zeros(max(kmax - 1, 0) + 1, dtype=float)
            if len(g):
                g[0] = 1.0
                for m in range(1, len(g)):
                    g[m] = fi[m] - w[j] * g[m - 1]
            total = 0.0
            for k in range(2, kmax + 1):
                if ek[k] > 0:
                    total += nk[k] * w[i] * w[j] * g[k-2] / ek[k]
            pos_pair_exp[i, j] = pos_pair_exp[j, i] = total
    E = np.zeros((T, T), dtype=float)
    for a in range(T):
        for b in range(a + 1, T):
            v = pos_pair_exp[BLOCKS[a][:, None], BLOCKS[b][None, :]].sum()
            E[a, b] = E[b, a] = v
    return E


def observed_O(X: np.ndarray) -> np.ndarray:
    C = X.reshape(len(X), T, 3).sum(axis=2, dtype=np.int16)
    O = C.T @ C
    np.fill_diagonal(O, 0)
    return O.astype(float)


def D_from_OE(O: np.ndarray, E: np.ndarray, pseudo: float = 0.5) -> float:
    iu = np.triu_indices(len(O), 1)
    ok = E[iu] > 0
    if ok.sum() <= 2:
        return float("nan")
    return float(np.std(np.log((O[iu][ok] + pseudo) / (E[iu][ok] + pseudo)), ddof=0))


def weights_from_X(X: np.ndarray) -> np.ndarray:
    q = np.clip(X.mean(axis=0), 1e-6, 0.999)
    return q / (1.0 - q)


def draw_uniform_distinct(rng: np.random.Generator, n: int, k: int, p: int) -> np.ndarray:
    """Uniform random k-subsets represented as unsorted integer rows."""
    if k == 0:
        return np.empty((n, 0), dtype=np.int16)
    out = rng.integers(0, p, size=(n, k), dtype=np.int16)
    bad = np.any(np.diff(np.sort(out, axis=1), axis=1) == 0, axis=1)
    # Resample only rows with collisions. Conditional on no collision, ordered tuples are uniform.
    while np.any(bad):
        m = int(bad.sum())
        out[bad] = rng.integers(0, p, size=(m, k), dtype=np.int16)
        bad = np.any(np.diff(np.sort(out, axis=1), axis=1) == 0, axis=1)
    return out


def draw_weighted_fixed_k(rng: np.random.Generator, w: np.ndarray, n: int, k: int) -> np.ndarray:
    """Exact product-weight k-subsets via rejection from a uniform k-subset proposal."""
    if n == 0 or k == 0:
        return np.empty((n, k), dtype=np.int16)
    p = len(w)
    wn = np.asarray(w, float) / np.max(w)
    out = np.empty((n, k), dtype=np.int16)
    pending = np.arange(n)
    logw = np.log(wn)
    while pending.size:
        cand = draw_uniform_distinct(rng, pending.size, k, p)
        log_accept = logw[cand].sum(axis=1)
        accept = np.log(rng.random(pending.size)) <= log_accept
        if np.any(accept):
            out[pending[accept]] = cand[accept]
        pending = pending[~accept]
    return out


def refit_null(X: np.ndarray, B: int, seed: int) -> dict:
    """Conditional refit null, independently implemented."""
    rng = np.random.default_rng(seed)
    X = np.asarray(X, dtype=bool)
    n, p = X.shape
    if p != P:
        raise ValueError(f"expected {P} positions, got {p}")
    k = X.sum(axis=1).astype(int)
    kmax = int(k.max())
    nk = np.bincount(k, minlength=kmax+1).astype(float)
    w = weights_from_X(X)
    Oobs = observed_O(X)
    Eobs = pair_expectations(w, nk)
    Dobs = D_from_OE(Oobs, Eobs)
    by_k = {int(v): int(np.sum(k == v)) for v in np.unique(k) if v >= 2}
    ks = k[k >= 2]
    vals = np.empty(B, dtype=float)
    wsumprob = w / w.sum()
    n1 = int(nk[1]) if len(nk) > 1 else 0
    for b in range(B):
        # Row identities are irrelevant to O because only rows with k >= 2 contribute.
        C = np.zeros((len(ks), T), dtype=np.int16)
        pos_counts = np.zeros(p, dtype=np.int64)
        offset = 0
        for kval, nrows in by_k.items():
            arr = draw_weighted_fixed_k(rng, w, nrows, kval)
            pos_counts += np.bincount(arr.ravel(), minlength=p)
            c = np.zeros((nrows, T), dtype=np.int16)
            row_idx = np.repeat(np.arange(nrows), kval)
            block_idx = (arr // 3).ravel()
            np.add.at(c, (row_idx, block_idx), 1)
            C[offset:offset+nrows] = c
            offset += nrows
        # k=1 rows contribute to fitted site rates, but never to cross-block O.
        if n1:
            pos_counts += rng.multinomial(n1, wsumprob)
        qd = np.clip(pos_counts / n, 1e-6, 0.999)
        wd = qd / (1.0 - qd)
        Ed = pair_expectations(wd, nk)
        Od = C.T @ C
        np.fill_diagonal(Od, 0)
        vals[b] = D_from_OE(Od, Ed)
    return {
        "D": Dobs,
        "null_mean": float(vals.mean()),
        "null_sd": float(vals.std(ddof=0)),
        "null_p975": float(np.quantile(vals, 0.975)),
        "ratio": float(Dobs / vals.mean()),
        "exceed": int(np.sum(vals >= Dobs)),
        "B": int(B), "seed": int(seed),
        "k_counts": {str(k): int(v) for k, v in zip(*np.unique(k, return_counts=True))},
        "acceptance_sampler": "exact uniform-subset rejection with product(w) acceptance",
        "null_values": vals.tolist(),
    }


def make_independent(rng, N, rate):
    return rng.random((N, P)) < rate


def make_parity(rng, N, hot=0.15, cold=0.005):
    H = rng.random((N, T)) < 0.5
    H[:, -1] = H[:, :-1].sum(axis=1) % 2 == 1
    rates = np.repeat(np.where(H, hot, cold), 3, axis=1)
    return rng.random((N, P)) < rates


def run_grid(N=50000, K=40, B=1000, seed=20261217, rates=(0.005, 0.01, 0.02, 0.05), parity_K=10):
    rng = np.random.default_rng(seed)
    per = K // len(rates)
    extra = K % len(rates)
    rows = []
    idx = 0
    for ri, rate in enumerate(rates):
        reps = per + (1 if ri < extra else 0)
        for rep in range(reps):
            X = make_independent(rng, N, rate)
            t0 = time.time()
            out = refit_null(X, B, seed + 100000 + idx)
            rows.append({"kind":"independent", "rate":rate, "rep":rep, "seconds":time.time()-t0, **out})
            idx += 1
            print(json.dumps(rows[-1]), flush=True)
    parity_rows = []
    for rep in range(parity_K):
        X = make_parity(rng, N)
        t0 = time.time()
        out = refit_null(X, B, seed + 900000 + rep)
        parity_rows.append({"kind":"parity", "rep":rep, "seconds":time.time()-t0, **out})
        print(json.dumps(parity_rows[-1]), flush=True)
    return rows, parity_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--N', type=int, default=50000)
    ap.add_argument('--K', type=int, default=40)
    ap.add_argument('--B', type=int, default=1000)
    ap.add_argument('--parity-K', type=int, default=10)
    ap.add_argument('--seed', type=int, default=20261217)
    ap.add_argument('--rates', type=float, nargs='+', default=[0.005,0.01,0.02,0.05])
    ap.add_argument('--out', default='/mnt/data/round20_refit_results.json')
    a=ap.parse_args()
    t=time.time()
    rows, parity_rows=run_grid(a.N,a.K,a.B,a.seed,tuple(a.rates),a.parity_K)
    with open(a.out,'w') as f:
        json.dump({"N":a.N,"B":a.B,"K":a.K,"rates":a.rates,"seed":a.seed,"independent":rows,"parity":parity_rows,"seconds_total":time.time()-t},f,indent=2)
    print(json.dumps({"saved":a.out,"seconds_total":time.time()-t,"independent_n":len(rows),"parity_n":len(parity_rows)}),flush=True)

if __name__ == '__main__':
    main()


def draw_block_conditioned(rng: np.random.Generator, w: np.ndarray, nrows: int, k: int, F: np.ndarray, block_poly: np.ndarray):
    """Exact draw of nrows fixed-k subsets, represented by per-triplet counts and pooled site counts.

    The conditional Bernoulli law factorizes across triplets through each triplet's elementary
    symmetric polynomial of order 0..3. First sample the triplet error counts conditional on total k;
    then sample the exact within-triplet subset conditional on each count.
    """
    if nrows == 0:
        return np.zeros((0, T), dtype=np.int16), np.zeros(P, dtype=np.int64)
    rem = np.full(nrows, k, dtype=np.int16)
    C = np.zeros((nrows, T), dtype=np.int16)
    for b in range(T-1, -1, -1):
        r = rem.astype(int)
        denom = F[b+1, r]
        probs = np.zeros((nrows, 4), dtype=float)
        for c in range(4):
            valid = r >= c
            if np.any(valid):
                probs[valid, c] = block_poly[b, c] * F[b, r[valid] - c] / denom[valid]
        sums = probs.sum(axis=1)
        # Guard small floating-point roundoff in the categorical probabilities.
        probs /= sums[:, None]
        u = rng.random(nrows)
        cs = (u[:, None] > np.cumsum(probs, axis=1)).sum(axis=1).astype(np.int16)
        C[:, b] = cs
        rem -= cs
    if np.any(rem != 0):
        raise RuntimeError("block sampler failed to allocate the fixed number of errors")

    site_counts = np.zeros(P, dtype=np.int64)
    # Draw the exact position subset inside each 3-site block, conditional on c=1 or c=2.
    for b in range(T):
        wb = w[3*b:3*b+3]
        rows1 = np.flatnonzero(C[:, b] == 1)
        if rows1.size:
            p1 = wb / wb.sum()
            chosen = rng.choice(3, size=rows1.size, p=p1)
            site_counts[3*b:3*b+3] += np.bincount(chosen, minlength=3)
        rows2 = np.flatnonzero(C[:, b] == 2)
        if rows2.size:
            pairw = np.array([wb[0]*wb[1], wb[0]*wb[2], wb[1]*wb[2]], dtype=float)
            pairw /= pairw.sum()
            chosen = rng.choice(3, size=rows2.size, p=pairw)
            # chosen=0 -> omit site 2; 1 -> omit site 1; 2 -> omit site 0.
            site_counts[3*b:3*b+3] += np.array([rows2.size, rows2.size, rows2.size])
            site_counts[3*b + np.array([2, 1, 0])[chosen]] -= 1
        rows3 = int(np.sum(C[:, b] == 3))
        if rows3:
            site_counts[3*b:3*b+3] += rows3
    return C, site_counts


def refit_null_block_sampler(X: np.ndarray, B: int, seed: int) -> dict:
    """Same refit null as refit_null, but uses exact block-factorized conditional sampling."""
    rng = np.random.default_rng(seed)
    X = np.asarray(X, dtype=bool)
    n, p = X.shape
    k = X.sum(axis=1).astype(int)
    kmax = int(k.max())
    nk = np.bincount(k, minlength=kmax+1).astype(float)
    w = weights_from_X(X)
    obsD = D_from_OE(observed_O(X), pair_expectations(w, nk))
    k2 = k[k >= 2]
    by_k = {int(v): int(np.sum(k == v)) for v in np.unique(k) if v >= 2}
    n1 = int(nk[1]) if len(nk) > 1 else 0
    # Elementary symmetric polynomial within each triplet.
    block_poly = np.zeros((T, 4), dtype=float)
    for b in range(T):
        block_poly[b] = elem_sym(w[3*b:3*b+3], 3)
    # DP over the 15 blocks: F[b, r] = total weight of r errors in first b blocks.
    F = np.zeros((T+1, kmax+1), dtype=float)
    F[0,0] = 1.0
    for b in range(T):
        for c in range(4):
            if c <= kmax:
                F[b+1,c:] += block_poly[b,c] * F[b,:kmax+1-c]
    vals=np.empty(B)
    prob1=w/w.sum()
    for z in range(B):
        Cparts=[]; pos_counts=np.zeros(P,dtype=np.int64)
        for kval,nrows in by_k.items():
            Cg, pc=draw_block_conditioned(rng,w,nrows,kval,F,block_poly)
            Cparts.append(Cg); pos_counts+=pc
        if n1:
            pos_counts += rng.multinomial(n1,prob1)
        C=np.vstack(Cparts) if Cparts else np.zeros((0,T),dtype=np.int16)
        qd=np.clip(pos_counts/n,1e-6,0.999); wd=qd/(1-qd)
        Ed=pair_expectations(wd,nk)
        Od=C.T@C; np.fill_diagonal(Od,0)
        vals[z]=D_from_OE(Od,Ed)
    return {"D":obsD,"null_mean":float(vals.mean()),"null_sd":float(vals.std()),
            "null_p975":float(np.quantile(vals,.975)),"ratio":float(obsD/vals.mean()),
            "exceed":int(np.sum(vals>=obsD)),"B":B,"seed":seed,
            "sampler":"exact block-factorized conditional Bernoulli"}
