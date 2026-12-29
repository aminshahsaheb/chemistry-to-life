"""Round 35: how often a correct method passes the proposed criteria, with the Monte Carlo error of the threshold.

    python3 -I pass_rates.py

The method is correct by construction: the maximum has the same distribution in training and validation. The
threshold is the 97.5th percentile of T training families, so its true tail probability p is Beta(r, T + 1 - r) with
r = round(0.025 T). Validation: V = 1,000 families, passed with at most 36 above the threshold. Plug-in against oracle:
two thresholds, the same validation families, and the plug-in count may exceed the oracle count by at most 10 (one
percentage point). "Separate training" draws the two thresholds from independent training families; "shared random
numbers" is the limit in which they are equal when the fitted rates equal the true ones.
"""
import numpy as np

rng = np.random.default_rng(35)
V, LIMIT, REPS = 1000, 36, 1_000_000
print("exact threshold (p = 0.025): one cell passes", f"{np.mean(rng.binomial(V, 0.025, REPS) <= LIMIT):.3f}")
print("\nT training   one cell   12 cells | plug-in within 1 point of oracle, separate training: one cell   12 cells")
for T in (1000, 2000, 4000, 8000):
    r = round(0.025 * T)
    p_o = rng.beta(r, T + 1 - r, REPS)
    p_p = rng.beta(r, T + 1 - r, REPS)
    lo, hi = np.minimum(p_o, p_p), np.maximum(p_o, p_p)
    both = rng.binomial(V, lo)                                   # above both thresholds
    between = rng.binomial(V - both, (hi - lo) / (1 - lo))       # above the lower one only
    fp_o = both + np.where(p_o > p_p, between, 0)
    fp_p = both + np.where(p_p > p_o, between, 0)
    one = np.mean(fp_o <= LIMIT)
    margin = np.mean(fp_p - fp_o <= 10)
    print(f"{T:10d}   {one:8.3f}   {one ** 12:8.3f} |{'':52s} {margin:8.3f}   {margin ** 12:8.3f}")
