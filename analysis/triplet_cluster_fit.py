"""Triplet-level error clustering: a HYPOTHESIS about QT45 (not a finding).

If errors occur per triplet (the unit of addition) and a wrong triplet carries on
average m wrong nucleotides, then
    P(perfect) = (1 - 3(1-q)/m) ** T,
with T triplet additions. m is a FITTED parameter until read-level data are analysed.
Inputs below come from the QT45 text (Gianni et al. 2026): (-) strand 94.1% per-nt,
10.9% perfect. T=15 for (-). The number of triplet additions for (+) is unconfirmed
(GPT claims 13 triplets + one hexamer), so T is a sensitivity parameter.
"""
import math


def fit_m(q_nt: float, perfect: float, T: int = 15) -> float:
    e_t = 1.0 - perfect ** (1.0 / T)
    return (1.0 - q_nt) * 3.0 / e_t


def nt_fidelity_from_m(m: float, perfect: float, T: int) -> float:
    e_t = 1.0 - perfect ** (1.0 / T)
    return 1.0 - e_t * m / 3.0


def independent_perfect(q_nt: float, L: int = 45) -> float:
    return q_nt ** L


def mixture_perfect(qa: float, qb: float, L: int = 45) -> float:
    """Equal mixture of two molecule classes; heterogeneity between molecules RAISES P(perfect)."""
    return 0.5 * (qa ** L + qb ** L)


def report() -> str:
    m = fit_m(0.941, 0.109, 15)
    out = [f"(-): independent model predicts perfect={independent_perfect(0.941):.3f} (observed 0.109)",
           f"(-): fitted m = {m:.3f} wrong nt per wrong triplet (T=15)"]
    for T in (13, 14, 15):
        out.append(f"(+): T={T}: implied nt fidelity with same m = {nt_fidelity_from_m(m, 0.434, T):.4f}")
    out.append(f"independent-error nt fidelity for (+) perfect=0.434: "
               f"L=45 -> {0.434 ** (1/45):.4f}; L=39 -> {0.434 ** (1/39):.4f}")
    out.append(f"mixture 0.98/0.90 (mean 0.94): perfect={mixture_perfect(0.98, 0.90):.4f} vs fixed q=0.94: {0.94 ** 45:.4f}")
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
