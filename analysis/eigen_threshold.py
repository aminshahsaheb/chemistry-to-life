"""Eigen error threshold, single-peak model.

sigma_min = 1/Q, where Q = probability that one copying cycle yields a perfect copy.
Independent per-nucleotide errors: Q = q**L, so sigma_min = q**(-L) (exact);
exp(L*(1-q)) is only an approximation and overestimates it.

Label: MODEL. Nothing here is an observation of self-replication.
"""
import math


def sigma_min_independent(q: float, L: int) -> float:
    return q ** (-L)


def sigma_min_exp_approx(q: float, L: int) -> float:
    return math.exp(L * (1.0 - q))


def l_max(q: float, sigma: float) -> float:
    """Longest genome kept at selective advantage `sigma` for per-nt fidelity q."""
    return math.log(sigma) / (-math.log(q))


def sigma_min_from_perfect_fraction(perfect: float) -> float:
    """Use the measured fraction of perfect full-length products as Q."""
    return 1.0 / perfect


def report() -> str:
    q, L = 0.941, 45
    out = []
    out.append(f"q={q}, L={L}: sigma_min exact={sigma_min_independent(q, L):.2f}, "
               f"exp-approx={sigma_min_exp_approx(q, L):.2f}")
    out.append("L_max (exact) for sigma = 2, 5, 10, 100: " +
               ", ".join(f"{l_max(q, s):.1f}" for s in (2, 5, 10, 100)))
    for name, perfect in (("(-) strand, random 64-triplet pool", 0.109),
                          ("(+) strand", 0.434)):
        out.append(f"{name}: perfect={perfect:.3f} -> sigma_min={sigma_min_from_perfect_fraction(perfect):.2f}")
    qc = 0.109 * 0.434
    out.append(f"two-step bound (assumes independence + single peak): Q={qc:.4f} -> sigma_min={1/qc:.1f}")
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
