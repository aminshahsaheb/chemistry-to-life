"""Round 36: calibration and power of the per-file test, on synthetic reads only.

    python3 -I rule_study.py REPOSITORY W OUT.jsonl [--budget SECONDS]     (W holds rule.so; resumable)
    python3 -I rule_study.py --summary OUT.jsonl

One line per data set: the rank p-value of the three rules of common.scores(), the identical-read diagnostic, and the
null centre and spread of C. "family" groups seven consecutive data sets of a null scenario with the strands of the
seven files (four (-), three (+)). Holm over seven files rejects at least one of them exactly when the smallest p is at
most 0.05/7; the files are independent data, so nothing else about the family has to be simulated.
"""
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402

FAMILY = ("minus",) * 4 + ("plus",) * 3
ALPHA7 = 0.05 / 7
DRAWS = 199
MIN_K = 4


def poisson(lam):
    return lambda rng, n: 1 + rng.poisson(lam, n)


def share_twice(share):
    return lambda rng, n: 1 + (rng.random(n) < share)


# name: (number of data sets, reads, strands, arguments of Engine.reads, sweeps, variants)
PLAN = {
    "null-uneven": (7000, 600, FAMILY, dict(profile=0.7, rate=0.04), 2, ("moved",)),
    "null-hetero": (7000, 600, FAMILY, dict(profile=1.2, quality=1.0, rate=0.05), 2, ("moved",)),
    "planted-0.5": (500, 1500, FAMILY, dict(planted=0.005), 2, ("moved",)),
    "planted-1": (500, 1500, FAMILY, dict(planted=0.01), 2, ("moved",)),
    "planted-2": (500, 1500, FAMILY, dict(planted=0.02), 2, ("moved",)),
    "copies-5pct-twice": (600, 1000, FAMILY, dict(copies="twice5"), 2, ("moved",)),
    "copies-poisson1": (600, 1000, FAMILY, dict(copies="p1"), 2, ("moved",)),
    "copies-poisson4": (600, 1000, FAMILY, dict(copies="p4"), 2, ("moved",)),
    "hexamer-damaged": (1000, 1500, ("plus",), dict(rate=0.02, damaged_hexamer=0.2), 2, ("moved", "held")),
    "planted-1-sweeps-1": (500, 1500, FAMILY, dict(planted=0.01), 1, ("moved",)),
    "planted-1-sweeps-8": (500, 1500, FAMILY, dict(planted=0.01), 8, ("moved",)),
}
COPIES = {"twice5": share_twice(0.05), "p1": poisson(1.0), "p4": poisson(4.0)}


def one(job):
    repo, work, name, rep = job
    count, n, strands, args, sweeps, variants = PLAN[name]
    engine = K.Engine(repo, work)
    strand = strands[rep % len(strands)]
    args = dict(args)
    if "copies" in args:
        args["copies"] = COPIES[args["copies"]]
    # the two sweep-length scenarios use the data sets of planted-1
    rng = np.random.default_rng(K.seed_of("data", name.split("-sweeps")[0], rep))
    mask, letters = engine.reads(strand, rng, n, **args)
    out = {"scenario": name, "rep": rep, "strand": strand}
    for variant in variants:
        ratios, collisions, n_k, sizes = engine.states(
            strand, mask, letters, K.seed_of("chain", name, rep, variant), DRAWS, sweeps, variant == "held", MIN_K)
        t = K.scores(ratios)
        deff = 1 + 2 * max(0.0, collisions[0] - collisions[1:].mean()) / max(n_k, 1)
        row = {f"p_{rule}": K._rank_p(v) for rule, v in t.items()}
        for rule in ("gpt", "centred"):                      # sensitivity: observed score shrunk by the design effect
            v = t[rule].copy()
            if v[0] > 0:
                v[0] /= np.sqrt(deff)
            row[f"p_{rule}_deff"] = K._rank_p(v)
        c = ratios[:, :, 0] - np.maximum(ratios[:, :, 1], ratios[:, :, 2])
        row.update(p_identical=K._rank_p(collisions), identical=float(collisions[0]),
                   identical_null=float(collisions[1:].mean()), n_k=n_k, deff=float(deff),
                   c_obs=c[0].tolist(), c_mean=c[1:].mean(0).tolist(), c_sd=c[1:].std(0, ddof=1).tolist(),
                   kept=int(sizes[0]))
        out[variant] = row
    return out


def wilson(x, n):
    z = 1.959964
    p = x / n
    mid = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return f"{100 * p:5.2f}% [{100 * (mid - half):.2f}, {100 * (mid + half):.2f}]"


def summary(path):
    rows = [json.loads(line) for line in Path(path).read_text().splitlines()]
    print(f"{len(rows)} data sets, {DRAWS} draws each; share of data sets rejected, with 95% Wilson intervals\n")
    for level, label in ((0.05, "p <= 0.05"), (ALPHA7, "p <= 0.05/7 (Holm over seven files)")):
        print(label)
        print(f"{'scenario':20s} {'variant':7s} {'sets':>5s}  " + "  ".join(f"{r:22s}" for r in ("gpt", "no-gate", "centred")))
        for name in PLAN:
            for variant in PLAN[name][5]:
                group = [r[variant] for r in rows if r["scenario"] == name]
                if group:
                    cells = [wilson(sum(r[f"p_{rule}"] <= level for r in group), len(group))
                             for rule in ("gpt", "no-gate", "centred")]
                    print(f"{name:20s} {variant:7s} {len(group):5d}  " + "  ".join(f"{c:22s}" for c in cells))
        print()
    print("Holm over families of seven files (global null): families with at least one rejection")
    for name in ("null-uneven", "null-hetero"):
        group = sorted((r for r in rows if r["scenario"] == name), key=lambda r: r["rep"])
        families = [group[i:i + 7] for i in range(0, len(group) - 6, 7)]
        for rule in ("gpt", "no-gate", "centred"):
            hit = sum(min(r["moved"][f"p_{rule}"] for r in f) <= ALPHA7 for f in families)
            print(f"  {name:14s} {rule:8s} {hit:4d} of {len(families)} = {wilson(hit, len(families))}")
    print(f"\nidentical reads among those with >= {MIN_K} substitutions, and the design-effect sensitivity (p <= 0.05)")
    print(f"{'scenario':20s} {'variant':7s} {'identical rejects':22s} {'smallest p':>10s} {'mean excess':>11s} "
          f"{'mean deff':>9s} {'gpt':>8s} {'gpt, deff':>10s} {'centred':>8s} {'centred, deff':>13s}")
    for name in PLAN:
        for variant in PLAN[name][5]:
            group = [r[variant] for r in rows if r["scenario"] == name]
            if group:
                share = lambda key: sum(r[key] <= 0.05 for r in group) / len(group)
                print(f"{name:20s} {variant:7s} {wilson(sum(r['p_identical'] <= 0.05 for r in group), len(group)):22s} "
                      f"{sum(r['p_identical'] <= 1 / (DRAWS + 1) + 1e-9 for r in group) / len(group):10.1%} "
                      f"{np.mean([r['identical'] - r['identical_null'] for r in group]):11.2f} "
                      f"{np.mean([r['deff'] for r in group]):9.2f} {share('p_gpt'):8.1%} {share('p_gpt_deff'):10.1%} "
                      f"{share('p_centred'):8.1%} {share('p_centred_deff'):13.1%}")


if __name__ == "__main__":
    if sys.argv[1] == "--summary":
        summary(sys.argv[2])
        sys.exit()
    repo, work, out = str(Path(sys.argv[1]).resolve()), str(Path(sys.argv[2]).resolve()), Path(sys.argv[3])
    budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 1e9
    done = set()
    if out.exists():
        done = {(d["scenario"], d["rep"]) for d in map(json.loads, out.read_text().splitlines())}
    jobs = [(repo, work, name, rep) for name in PLAN for rep in range(PLAN[name][0]) if (name, rep) not in done]
    print(f"{len(done)} data sets already there, {len(jobs)} to run", flush=True)
    start = time.time()
    with Pool(2) as pool, open(out, "a") as fh:
        for i in range(0, len(jobs), 40):
            if time.time() - start > budget:
                break
            for result in pool.map(one, jobs[i:i + 40], chunksize=1):
                fh.write(json.dumps(result) + "\n")
            fh.flush()
    print(f"stopped after {time.time() - start:.0f} s; {sum(1 for _ in open(out))} data sets in the file")
