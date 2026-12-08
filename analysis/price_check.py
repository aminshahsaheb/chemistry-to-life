"""Numerical check of the multilevel Price decomposition (molecule-level weights).

w_bar * dz_bar = Cov_pi(w_k, z_k) + sum_k pi_k Cov_{i|k}(w_ik, z_ik) + E(w * dz),   pi_k = n_k / n.
Label: accounting identity on SYNTHETIC data. It shows the algebra closes; it says nothing about real systems.
Equal-weight between-group covariance does NOT close the identity when group sizes differ.
"""
import collections
import random


def run(seed: int = 7, n_groups: int = 60, sizes=(2, 3, 5, 8, 13, 21, 34)):
    rnd = random.Random(seed)
    groups = []
    for _ in range(n_groups):
        n = rnd.choice(sizes)
        pg = rnd.betavariate(2, 2)
        groups.append([1 if rnd.random() < pg else 0 for _ in range(n)])
    inds = []
    for g, zs in enumerate(groups):
        pbar = sum(zs) / len(zs)
        for z in zs:
            w = max(0.0, 1.0 + 0.3 * (1 - z) + 1.5 * pbar)
            dz = rnd.gauss(0, 0.05)
            inds.append((g, z, w, dz))
    n = len(inds)
    wbar = sum(i[2] for i in inds) / n
    zbar = sum(i[1] for i in inds) / n
    cov_tot = sum((i[2] - wbar) * (i[1] - zbar) for i in inds) / n
    trans = sum(i[2] * i[3] for i in inds) / n
    by = collections.defaultdict(list)
    for i in inds:
        by[i[0]].append(i)
    between = within = 0.0
    wg, zg = [], []
    for lst in by.values():
        ng = len(lst)
        pi = ng / n
        w_k = sum(x[2] for x in lst) / ng
        z_k = sum(x[1] for x in lst) / ng
        between += pi * (w_k - wbar) * (z_k - zbar)
        within += pi * sum((x[2] - w_k) * (x[1] - z_k) for x in lst) / ng
        wg.append(w_k)
        zg.append(z_k)
    mw, mz = sum(wg) / len(wg), sum(zg) / len(zg)
    between_eq = sum((a - mw) * (b - mz) for a, b in zip(wg, zg)) / len(wg)
    return dict(cov_total=cov_tot, between=between, within=within,
                identity_gap=cov_tot - between - within, between_equal_weight=between_eq,
                transmission=trans, total_change=cov_tot + trans)


if __name__ == "__main__":
    for k, v in run().items():
        print(f"{k:22s} {v: .6f}")
