"""Round 36: the definition that Claude proposes, run exactly as proposed.

    python3 -I proposed_rule.py REPOSITORY W OUT.jsonl [--budget SECONDS]
    python3 -I proposed_rule.py --summary OUT.jsonl RULE_STUDY.jsonl

Written after rule_study.py and real_sizes.py had shown that C is far from 0 under the conditional null at the sizes of
the files, and that a sign condition inside the statistic makes p jump with the random draws (gate_case.py).

Statistic: every frame divided by its own mean over the states (D = R / mean R), C' = D0 - max(D1, D2), for each set
Z = (C' - mean) / SD, T = the larger Z of the two sets; no condition inside. p = rank of the observed T.
Claim: p at or below the level AND, in the set that gives the observed T, D0 > 1 and C' > 0. A condition added after a
valid test can only lower the rate of false claims.

Same data sets and same chain seeds as rule_study.py, so the two tables are paired data set by data set.
"""
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402
import rule_study as R  # noqa: E402

PLAN = {"null-uneven": 2100, "null-hetero": 2100, "planted-0.5": 500, "planted-1": 500, "planted-2": 500}


def proposed(ratios):
    """(p, direction) of the proposed rule; direction: D0 > 1 and C' > 0 in the set that gives the observed T."""
    d = ratios / ratios.mean(0, keepdims=True)
    c = d[:, :, 0] - np.maximum(d[:, :, 1], d[:, :, 2])
    z = (c - c.mean(0)) / c.std(0, ddof=1)
    best = int(np.argmax(z[0]))
    return K._rank_p(z.max(1)), bool(d[0, best, 0] > 1 and c[0, best] > 0)


def one(job):
    repo, work, name, rep = job
    _, n, strands, args, sweeps, _ = R.PLAN[name]
    engine = K.Engine(repo, work)
    strand = strands[rep % len(strands)]
    mask, letters = engine.reads(strand, np.random.default_rng(K.seed_of("data", name, rep)), n, **args)
    ratios = engine.states(strand, mask, letters, K.seed_of("chain", name, rep, "moved"), R.DRAWS, sweeps, False,
                           R.MIN_K)[0]
    p, direction = proposed(ratios)
    return {"scenario": name, "rep": rep, "p": p, "direction": direction, "p_no_gate": K.rules(ratios)["no-gate"]}


def summary(path, study):
    rows = K.records(path)
    old = {(d["scenario"], d["rep"]): d["moved"] for d in K.records(study)}
    assert all(r["p_no_gate"] == old[r["scenario"], r["rep"]]["p_no-gate"] for r in rows), "not the same draws"
    print(f"{len(rows)} data sets, the same draws as rule_study.py (checked on the no-gate p-values)\n")
    for level, label in ((0.05, "p <= 0.05"), (R.ALPHA7, "p <= 0.05/7")):
        print(label)
        print(f"{'scenario':12s} {'sets':>5s}  {'proposed: test':22s} {'proposed: claim':22s} {'gpt':22s} {'no-gate':22s}")
        for name in PLAN:
            group = [r for r in rows if r["scenario"] == name]
            if group:
                n = len(group)
                print(f"{name:12s} {n:5d}  {R.wilson(sum(r['p'] <= level for r in group), n):22s} "
                      f"{R.wilson(sum(r['p'] <= level and r['direction'] for r in group), n):22s} "
                      f"{R.wilson(sum(old[name, r['rep']]['p_gpt'] <= level for r in group), n):22s} "
                      f"{R.wilson(sum(r['p_no_gate'] <= level for r in group), n):22s}")
        print()
    print("Holm over families of seven files (global null): families with at least one rejection")
    for name in ("null-uneven", "null-hetero"):
        group = [r for r in rows if r["scenario"] == name]
        families = [group[i:i + 7] for i in range(0, len(group) - 6, 7)]
        for label, ok in (("test", lambda r: True), ("claim", lambda r: r["direction"])):
            hit = sum(any(r["p"] <= R.ALPHA7 and ok(r) for r in f) for f in families)
            print(f"  {name:12s} {label:6s} {hit:4d} of {len(families)} = {R.wilson(hit, len(families))}")


if __name__ == "__main__":
    if sys.argv[1] == "--summary":
        summary(sys.argv[2], sys.argv[3])
        sys.exit()
    repo, work, out = str(Path(sys.argv[1]).resolve()), str(Path(sys.argv[2]).resolve()), Path(sys.argv[3])
    budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 1e9
    done = set()
    if out.exists():
        done = {(d["scenario"], d["rep"]) for d in map(json.loads, out.read_text().splitlines())}
    jobs = [(repo, work, name, rep) for name, n in PLAN.items() for rep in range(n) if (name, rep) not in done]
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
