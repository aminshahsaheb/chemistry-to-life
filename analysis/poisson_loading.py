"""Poisson loading of a compartment with molecules at bulk concentration.

lambda = C * N_A * V.  P(empty) = exp(-lambda).  Label: MODEL (no protocell data).
Joint presence of several components equals the product of single-component
probabilities ONLY if loading is independent (a complex loads as one unit).
"""
import math

N_A = 6.02214076e23


def vesicle_volume_litres(diameter_m: float) -> float:
    return (4.0 / 3.0) * math.pi * (diameter_m / 2.0) ** 3 * 1000.0


def mean_copies(conc_molar: float, diameter_m: float) -> float:
    return conc_molar * N_A * vesicle_volume_litres(diameter_m)


def p_empty(conc_molar: float, diameter_m: float) -> float:
    return math.exp(-mean_copies(conc_molar, diameter_m))


def p_present(conc_molar: float, diameter_m: float) -> float:
    return 1.0 - p_empty(conc_molar, diameter_m)


def p_all_present_independent(concs_molar, diameter_m: float) -> float:
    out = 1.0
    for c in concs_molar:
        out *= p_present(c, diameter_m)
    return out


def p_some_daughter_empty_symmetric(n_molecules: int) -> float:
    """n molecules split binomially (p=1/2) into two daughters: P(>=1 empty daughter) = 2**(1-n)."""
    return 2.0 ** (1 - n_molecules)


def report() -> str:
    rows = []
    for label, conc in (("template/primer 8 nM", 8e-9), ("ribozyme 80 nM", 80e-9)):
        for d in (100e-9, 200e-9, 1e-6, 10e-6):
            lam = mean_copies(conc, d)
            rows.append(f"{label:22s} d={d*1e9:8.0f} nm  lambda={lam:10.4g}  P(empty)={math.exp(-lam):.4f}")
    j = p_all_present_independent([8e-9, 8e-9, 80e-9], 1e-6)
    rows.append(f"1 um vesicle, template+primer+ribozyme independent: {j:.3f}")
    rows.append("P(>=1 empty daughter) for n=2,3,5,10: " +
                ", ".join(f"{p_some_daughter_empty_symmetric(n):.4f}" for n in (2, 3, 5, 10)))
    return "\n".join(rows)


if __name__ == "__main__":
    print(report())
