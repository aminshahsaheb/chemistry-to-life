"""POST HOC readings of the OPEN7-B3 run, formed after its results were seen. Nothing here was registered and no
threshold here is proposed as a rule. Synthetic only.

    python3 -I analysis/open7b3_posthoc.py analysis/results/open7b3_run1

(a) How often do the two co-primary sets agree on an excess that only the pairs made?
(b) What does E do on the reads that carry no pair, whose errors are independent?
(c) The null standard errors of R0, R1, R2 for those reads at p = 0.005 (first repetition of each arm and strand,
    generated again from its seed), next to the registered floor of 0.05 for the denominator of E.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analysis import open7b3_scenarios as B  # noqa: E402
from analysis import track_b_03_report as T  # noqa: E402

RATES = ("s000", "s005", "s020")


def agreement(results, floor):
    """Data sets in which S0-model and S0-anchor both have R0 above `floor` and an estimable E above 1."""
    def shows(s):
        return s["E"] is not None and s["E"] > 1 and s["R0"] > floor
    return sum(shows(r["sets"]["S0-model"]) and shows(r["sets"]["S0-anchor"]) for r in results)


def contrast_without_pairs(results):
    values = [r["reads_without_pair"]["E"] for r in results]
    estimable = [v for v in values if v is not None]
    return dict(data_sets=len(values), estimable=len(estimable), lowest=min(estimable, default=None),
                highest=max(estimable, default=None), negative=sum(v < 0 for v in estimable),
                above_1_15=sum(v > 1.15 for v in estimable))


def null_errors(arm, strand, repetition=1, n=B.N_READS):
    spans, paired, _apart, _unchanged = B.generate(arm, strand, repetition, n)
    codes = T.error_codes("".join(s for s, p in zip(spans, paired) if not p).encode(), strand)
    w = T.within_triplet(codes, strand, B=0, seed=0)
    return {k: w[k] for k in ("N", "reads_2plus", "R0_null_se", "R1_null_se", "R2_null_se")}


def main(argv=None):
    directory = (argv or sys.argv[1:])[0]
    results = [r for r in B.load(directory) if "failed" not in r]
    by_rate = {p: [r for r in results if r["arm"].startswith(p)] for p in RATES}
    print("POST HOC. data sets:", len(results))
    print("\n(a) both S0-model and S0-anchor show R0 above the floor and E above 1")
    print("    rate   data sets   R0>1   R0>1.5   R0>2")
    for p in RATES:
        print(f"    {p}   {len(by_rate[p]):9d}   " + "   ".join(f"{agreement(by_rate[p], f):4d}" for f in (1.0, 1.5, 2.0)))
    print("\n(b) E over the reads that carry no pair (independent errors)")
    for p in RATES:
        c = contrast_without_pairs(by_rate[p])
        span = "none" if c["lowest"] is None else f"{c['lowest']:.2f} to {c['highest']:.2f}"
        print(f"    {p}: estimable in {c['estimable']} of {c['data_sets']}; {span}; below 0: {c['negative']}; "
              f"above 1.15: {c['above_1_15']}")
    print("\n(c) null standard errors at p = 0.005, reads without a pair")
    print("    arm              strand      N  reads_2plus  se(R0)  se(R1)  se(R2)")
    for a in B.ARMS:
        if a.name.startswith("s005"):
            for strand in B.STRANDS:
                e = null_errors(a.name, strand)
                print(f"    {a.name:16s} {strand:5s} {e['N']:6d}  {e['reads_2plus']:11d}  "
                      + "  ".join(f"{e[k]:6.3f}" for k in ("R0_null_se", "R1_null_se", "R2_null_se")))


if __name__ == "__main__":
    main()
