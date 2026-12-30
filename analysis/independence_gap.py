"""Does "94.1 % per nucleotide, yet 10.9 % of products perfect" speak against independent errors? (ledger C-07, C-71)

C-07 compared 0.941^45 = 6.5 % with the observed 10.9 % and concluded that independence is not sufficient. The authors'
notebook computes the per-nucleotide number as the geometric mean of four base-type averages (C-71). Under independent
errors the share of perfect products is the product of the 45 per-position fidelities, which is a different function of
the same fidelities. `witness` returns a profile under which strictly independent errors give both published numbers of
the (-) strand. It says nothing about the profile of the real reads, which has to be computed from them.

    python3 -m analysis.independence_gap
"""
import numpy as np

from analysis.track_a_authors_filter import CORRECT

WINDOW = CORRECT["minus"][13:58]
BASES = "ACGT"


def type_geometric_mean(fidelity, window=WINDOW):
    """The notebook's number: average the fidelity over the positions of each base type, then the geometric mean."""
    means = [np.mean([f for f, base in zip(fidelity, window) if base == b]) for b in BASES]
    return float(np.prod(means) ** 0.25)


def perfect_independent(fidelity):
    """Share of perfect products when every position errs on its own."""
    return float(np.prod(fidelity))


def witness(perfect=0.109, position=31, weak=0.45, window=WINDOW):
    """One weak position (1-based), every other position equal, scaled so that the product is `perfect`."""
    fidelity = np.full(len(window), (perfect / weak) ** (1 / (len(window) - 1)))
    fidelity[position - 1] = weak
    return fidelity


if __name__ == "__main__":
    n = len(WINDOW)
    print(f"window of the (-) product: {', '.join(f'{b} {WINDOW.count(b)}' for b in BASES)}\n")
    print(f"{'profile, independent errors':34s} {'perfect':>8s} {'type mean F':>11s} {'F^45':>7s} {'plain mean':>10s}")
    for label, f in (("all positions equal", np.full(n, 0.109 ** (1 / n))),
                     ("one A position (31) at 0.45", witness()),
                     ("one A position (31) at 0.20", witness(weak=0.20)),
                     ("one G position (30) at 0.20", witness(position=30, weak=0.20))):
        F = type_geometric_mean(f)
        print(f"{label:34s} {perfect_independent(f):8.4f} {F:11.4f} {F ** n:7.4f} {f.mean():10.4f}")
