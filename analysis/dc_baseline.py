"""D_C baseline for the toy multilevel model (GPT's round-4 falsifier).

    D_C = pbar_C(s <= 0.2) - pbar_C(s >= 0.8)

pbar_C = mean cooperator fraction over the last 150 of 300 cycles (the same window as the earlier
tables). For each seed, D_C is the mean over the low-s grid {0, 0.1, 0.2} minus the mean over the
high-s grid {0.8, 0.9, 1.0}, so each seed gives one paired value. The interval is a percentile
bootstrap over seeds.

LABEL: toy MODEL, arbitrary parameters (beta=1, cost=0.2, tau=3, K=400, mu=0.002). It says what the
toy expects; a larger model is compared against it. Power note: where cooperators fix for every s
(N0 = 2) D_C is ~0 by construction, so the criterion cannot reject the toy there.
"""
import numpy as np
from analysis import multilevel_sim as M

S_LOW = (0.0, 0.1, 0.2)
S_HIGH = (0.8, 0.9, 1.0)


def dc_for_seed(N0, seed, s_low=S_LOW, s_high=S_HIGH, **kw):
    lo = [M.summarise(M.simulate(N0=N0, s=s, seed=seed, **kw))["p_mean"] for s in s_low]
    hi = [M.summarise(M.simulate(N0=N0, s=s, seed=seed, **kw))["p_mean"] for s in s_high]
    return float(np.mean(lo) - np.mean(hi)), float(np.mean(lo)), float(np.mean(hi))


def dc_table(N0s=(2, 5, 10, 50), seeds=range(1, 31), B=2000, boot_seed=0, **kw):
    rng = np.random.default_rng(boot_seed)
    out = []
    for N0 in N0s:
        v = np.array([dc_for_seed(N0, sd, **kw) for sd in seeds])
        d = v[:, 0]
        boots = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(B)])
        out.append(dict(N0=N0, n_seeds=len(d), D_C=float(d.mean()), lo=float(np.percentile(boots, 2.5)),
                        hi=float(np.percentile(boots, 97.5)), p_low=float(v[:, 1].mean()),
                        p_high=float(v[:, 2].mean()), frac_seeds_Dgt0=float((d > 0.01).mean())))
    return out


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    print("N0  seeds   D_C     95% CI            p(s<=.2)  p(s>=.8)  seeds with D_C>0.01")
    for r in dc_table():
        print(f"{r['N0']:3d} {r['n_seeds']:5d} {r['D_C']:7.3f}  [{r['lo']:6.3f},{r['hi']:6.3f}]  "
              f"{r['p_low']:8.3f} {r['p_high']:9.3f}  {r['frac_seeds_Dgt0']:6.2f}")
