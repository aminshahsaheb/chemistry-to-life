"""Minimal multilevel-selection toy: cooperators (C), parasites (P), transient compartments,
incomplete mixing controlled by a stirring parameter s in [0, 1].

LABEL: toy MODEL with arbitrary parameters. It illustrates when within- and between-compartment
selection oppose each other and how composition memory changes the outcome. It is NOT a
prediction for real RNA systems and was not fitted to any data.

One round:
  1. Growth, tau steps. In compartment k with cooperator fraction p_k:
        w_C = 1 + beta*p_k - cost      (cooperator pays a cost, makes a public good)
        w_P = 1 + beta*p_k             (parasite free-rides)
  2. Mutation: each cooperator copy becomes a parasite with probability mu (deletion-type mutant).
  3. Reproduction of compartments: each of K daughters picks one parent k with probability
     proportional to the parent's total yield (compartment-level fitness; a physical lineage exists).
     Daughter content = N0 molecules, binomially sampled with cooperator probability
        p_d = (1-s) * p_parent + s * p_pool
     s = 0: daughter composition = parent's (full composition memory).
     s = 1: daughter composition = pooled average (no composition memory, though a parent still exists).
     (Inspired by the stirring parameter s of Ledoux et al. 2026, PNAS; my paraphrase, not their code.)

Price accounting of growth + mutation, molecule weights pi_k = n_k/n (here n_k = N0 for all k):
   w_bar * (p' - p) = Cov_between + Cov_within + E(w*dz)
   Cov_between = sum_k pi_k (wk - w_bar)(p_k - p)
   Cov_within  = sum_k pi_k p_k (1-p_k)(W_C,k - W_P,k)
   E(w*dz)     = -mu * X_C / n        (descendants of C lose the trait with probability mu)
Reproduction noise is recorded separately as `drift`; it is not part of the identity.
"""
import numpy as np


def simulate(K=400, N0=10, s=0.0, beta=1.0, cost=0.2, tau=3, mu=0.002,
             cycles=300, p0=0.5, seed=1):
    rng = np.random.default_rng(seed)
    nC = rng.binomial(N0, p0, K).astype(float)
    rows = []
    for t in range(cycles):
        nP = N0 - nC
        xC, xP = nC.copy(), nP.copy()
        for _ in range(tau):
            tot = xC + xP
            p = xC / tot
            xC = xC * (1 + beta * p - cost)
            xP = xP * (1 + beta * p)
        n = K * N0
        pk = nC / N0
        p_bar = nC.sum() / n
        wk = (xC + xP) / N0
        w_bar = (xC + xP).sum() / n
        WC = np.divide(xC, nC, out=np.zeros(K), where=nC > 0)
        WP = np.divide(xP, nP, out=np.zeros(K), where=nP > 0)
        both = (nC > 0) & (nP > 0)
        pi = 1.0 / K
        between = float((pi * (wk - w_bar) * (pk - p_bar)).sum()) / w_bar
        within = float((pi * pk * (1 - pk) * (WC - WP) * both).sum()) / w_bar
        trans = -mu * xC.sum() / (xC + xP).sum()
        # mutation, then reproduction
        xC2 = xC * (1 - mu)          # expected mutation flux (deterministic, keeps the identity exact)
        yield_k = xC + xP
        p_after = xC2.sum() / yield_k.sum()
        gap = (p_after - p_bar) - (between + within + trans)
        parent = rng.choice(K, size=K, p=yield_k / yield_k.sum())
        p_par = xC2[parent] / yield_k[parent]
        p_d = (1 - s) * p_par + s * p_after
        nC_new = rng.binomial(N0, p_d).astype(float)
        var_p = float(np.var(pk))
        r = var_p / (p_bar * (1 - p_bar)) if 0 < p_bar < 1 else float("nan")
        h = float(np.polyfit(p_par, nC_new / N0, 1)[0]) if np.std(p_par) > 1e-12 else float("nan")
        rows.append(dict(t=t, p=p_bar, between=between, within=within, trans=trans,
                         drift=nC_new.sum() / n - p_after, r=r, h_comp=h, gap=gap))
        nC = nC_new
    return rows


def summarise(rows, burn=150):
    tail = [x for x in rows if x["t"] >= burn]
    f = lambda k: float(np.nanmean([x[k] for x in tail])) if np.isfinite([x[k] for x in tail]).any() else float("nan")
    ok = [x for x in tail if np.isfinite(x["r"])]
    oppose = float(np.mean([(x["within"] < 0 < x["between"]) for x in ok])) if ok else float("nan")
    return dict(p_mean=f("p"), between=f("between"), within=f("within"), trans=f("trans"),
                r=f("r"), h_comp=f("h_comp"), oppose=oppose,
                max_gap=max(abs(x["gap"]) for x in rows))


def sweep(seeds=(1, 2, 3), **kw):
    out = []
    for N0 in (2, 5, 10, 50):
        for s in (0.0, 0.5, 0.9, 1.0):
            sm = [summarise(simulate(N0=N0, s=s, seed=sd, **kw)) for sd in seeds]
            agg = {k: float(np.nanmean([x[k] for x in sm])) for k in sm[0] if k != "max_gap"}
            agg["max_gap"] = max(x["max_gap"] for x in sm)
            out.append(dict(N0=N0, s=s, **agg))
    return out


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    print(" N0    s  p_mean  between  within   trans    r   h_comp oppose  max_gap")
    for r in sweep():
        print(f"{r['N0']:3d} {r['s']:4.1f} {r['p_mean']:7.3f} {r['between']:8.4f} {r['within']:8.4f} "
              f"{r['trans']:8.5f} {r['r']:6.3f} {r['h_comp']:6.2f} {r['oppose']:6.2f}  {r['max_gap']:.1e}")
