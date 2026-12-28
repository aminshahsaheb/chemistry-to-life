"""How often would a method whose true false-positive rate is 2.5 % pass the acceptance rule proposed in round 32?

    python3 -I pass_probability.py

Rule (GPT, question 3): per design cell, the observed rate is compatible with 2.5 % and the upper limit of its 95 %
interval is at most 5 %, with at least 200 outer replicates. He names no interval; both common ones are shown. Only the
upper-limit part is evaluated, so the true pass probability is at most the figure printed. Standard library only.
"""
from math import exp, lgamma, log


def cdf(x, n, p):
    term = lambda i: exp(lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) + i * log(p) + (n - i) * log(1 - p))
    return sum(term(i) for i in range(x + 1))


def exact_upper(x, n):                      # Clopper-Pearson, two-sided 95 %
    lo, hi = x / n, 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if cdf(x, n, mid) > 0.025 else (lo, mid)
    return hi


def wilson_upper(x, n, z=1.959964):
    p, d = x / n, 1 + z * z / n
    return (p + z * z / (2 * n) + z * (p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / d


for name, upper in (("exact", exact_upper), ("Wilson", wilson_upper)):
    for n in (200, 500, 1000, 2000):
        most = -1
        while upper(most + 1, n) <= 0.05:
            most += 1
        q = cdf(most, n, 0.025)
        print(f"{name:6s} {n:4d} outer: at most {most:2d} positives ({most / n:.1%}); true rate 2.5 % passes one cell "
              f"with probability {q:.3f}, all 16 cells with {q ** 16:.2g}, all 48 with {q ** 48:.2g}; "
              f"true rate 5 % passes one cell with {cdf(most, n, 0.05):.3f}")
