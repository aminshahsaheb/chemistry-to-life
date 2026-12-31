"""Round 36: two questions that the runs before this one leave open. Synthetic reads only.

    python3 -I extra_rules.py REPOSITORY W OUT.jsonl        (resumable)
    python3 -I extra_rules.py --summary OUT.jsonl[.gz] PROPOSED.jsonl[.gz]

1. both: proposed_rule.py asks for the direction (D0 > 1 and C' > 0) in the set that gives T. Asking for it in BOTH sets
   would replace the undefined "qualitative difference" of the two sets (D-20). It can only lower false claims; what
   does it cost in power? Same data sets and chain seeds as rule_study.py.
2. hidden: two read classes with different position profiles and independent errors inside each class (GPT's
   scenario of round 18, ledger C-89; analysis/triplet_scenarios.gen_hidden_profiles, (-) geometry). The conditional
   test has one position profile with a read factor, so this lies outside its null. How often does it reject?

Predictions: (1) asking for both sets loses less than one point of power at these planted shares.
(2) alternating and random classes at strong contrast are rejected at p <= 0.05/7 in nearly every data set, so that a
rejection cannot be read as dependence inside a molecule.
"""
import gzip
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402
import rule_study as R  # noqa: E402

PLANTED = ("planted-0.5", "planted-1", "planted-2")
CONTRASTS = {"strong": (0.15, 0.005, 0.0775), "weak": (0.06, 0.02, 0.04)}
ARRANGEMENTS = ("alternating", "contiguous", "random")
HIDDEN_READS, HIDDEN_REPS, DRAWS = 3000, 100, 199


def detail(ratios):
    """Everything a claim rule needs, for one data set."""
    d = ratios / ratios.mean(0, keepdims=True)
    c = d[:, :, 0] - np.maximum(d[:, :, 1], d[:, :, 2])
    z = (c - c.mean(0)) / c.std(0, ddof=1)
    return {"p": K._rank_p(z.max(1)), "best": int(np.argmax(z[0])), "d0": d[0, :, 0].tolist(), "c": c[0].tolist(),
            "r_anchor": ratios[0, 1].tolist()}


def one(job):
    repo, work, name, rep = job
    engine = K.Engine(repo, work)
    if name.startswith("planted"):
        _, n, strands, args, sweeps, _ = R.PLAN[name]
        strand = strands[rep % len(strands)]
        mask, letters = engine.reads(strand, np.random.default_rng(K.seed_of("data", name, rep)), n, **args)
        seed = K.seed_of("chain", name, rep, "moved")
    else:
        sys.path.insert(0, str(repo))
        from analysis import triplet_scenarios as T
        _, arrangement, contrast = name.split("/")
        strand, sweeps = "minus", 2.0
        rng = np.random.default_rng(K.seed_of("hidden", name, rep))
        high, low, mid = CONTRASTS[contrast]
        hit = T.gen_hidden_profiles(rng, HIDDEN_READS, high, low, mid, arrangement)
        ref = engine.geometry[strand][0]
        letters = ((ref[13:58] + rng.integers(1, 4, hit.shape)) % 4).astype(np.uint8)
        letters[~hit] = 0
        mask = (hit.astype(np.uint64) << np.arange(45, dtype=np.uint64)).sum(1, dtype=np.uint64)
        letters, mask = np.ascontiguousarray(letters), np.ascontiguousarray(mask)
        seed = K.seed_of("hidden-chain", name, rep)
    ratios = engine.states(strand, mask, letters, seed, DRAWS, sweeps, False, R.MIN_K)[0]
    return {"scenario": name, "rep": rep, **detail(ratios)}


def summary(path, proposed):
    rows = K.records(path)
    old = {(d["scenario"], d["rep"]): d for d in K.records(proposed)}
    planted = [r for r in rows if r["scenario"] in PLANTED]
    assert all(r["p"] == old[r["scenario"], r["rep"]]["p"] for r in planted), "not the same draws as proposed_rule.py"
    print(f"{len(planted)} planted data sets give the p-values of proposed_rule.py exactly\n")
    print(f"{'scenario':28s} {'sets':>4s} {'level':>6s}  {'test':22s} {'claim, best set':22s} {'claim, both sets':22s}")
    for name in dict.fromkeys(r["scenario"] for r in rows):
        group = [r for r in rows if r["scenario"] == name]
        n = len(group)
        for level, label in ((0.05, "0.05"), (R.ALPHA7, "0.05/7")):
            up = [[d > 1 and c > 0 for d, c in zip(r["d0"], r["c"])] for r in group]
            test = sum(r["p"] <= level for r in group)
            best = sum(r["p"] <= level and u[r["best"]] for r, u in zip(group, up))
            both = sum(r["p"] <= level and all(u) for r, u in zip(group, up))
            print(f"{name:28s} {n:4d} {label:>6s}  {R.wilson(test, n):22s} {R.wilson(best, n):22s} {R.wilson(both, n):22s}")
    print("\nmean R0, R1, R2 of the observed S0-anchor matrix, hidden classes")
    for name in dict.fromkeys(r["scenario"] for r in rows if r["scenario"].startswith("hidden")):
        m = np.mean([r["r_anchor"] for r in rows if r["scenario"] == name], axis=0)
        print(f"{name:28s} {m[0]:6.3f} {m[1]:6.3f} {m[2]:6.3f}")


if __name__ == "__main__":
    if sys.argv[1] == "--summary":
        summary(sys.argv[2], sys.argv[3])
        sys.exit()
    repo, work, out = str(Path(sys.argv[1]).resolve()), str(Path(sys.argv[2]).resolve()), Path(sys.argv[3])
    jobs = [(repo, work, name, rep) for name in PLANTED for rep in range(R.PLAN[name][0])]
    jobs += [(repo, work, f"hidden/{a}/{c}", rep) for a in ARRANGEMENTS for c in CONTRASTS for rep in range(HIDDEN_REPS)]
    done = set()  # added after a restart of the worker stopped the run at 1,116 data sets: finished ones are kept
    if out.exists():
        done = {(d["scenario"], d["rep"]) for d in K.records(out)}
    jobs = [j for j in jobs if (j[2], j[3]) not in done]
    print(f"{len(done)} data sets already there, {len(jobs)} to run", flush=True)
    with Pool(2) as pool, open(out, "a", encoding="utf-8") as fh:
        for result in pool.imap(one, jobs, chunksize=4):
            fh.write(json.dumps(result) + "\n")
            fh.flush()
    print(f"{len(done) + len(jobs)} data sets in the file")
