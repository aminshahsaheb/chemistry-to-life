"""Round 35: on the (+) strand, should the hexamer columns be redrawn with the others or held as observed?

    python3 -I conditional_hexamer.py REPOSITORY W OUT.jsonl [--budget SECONDS]

The hexamer at window offsets 21 to 26 enters the chain as one unit, so errors inside it need not be independent, and
the statistic leaves its columns out. Here a share of the reads carries a "wrong unit": substitutions at 2 or 3 of the
6 hexamer positions, on top of independent substitutions everywhere. The statistic has nothing to find. Two nulls on
S0-model: "all" redraws every substitution as in conditional_test.py; "held" exchanges only substitutions outside the
hexamer, which conditions on each read's hexamer. Synthetic reads only; written after conditional_test.py and
conditional_joint.py had been run, committed before its own run.
"""
import ctypes
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import conditional_test as C  # noqa: E402

PLAN = {"wrong-unit-2": (0.02, 600), "wrong-unit-10": (0.10, 600)}
HEXAMER = range(21, 27)


def null_values(kit, mask, letters, rng, tables, held):
    """C of DRAWS matrices by the parallel construction; substitutions in `held` columns never move."""
    ref = kit.geometry["plus"][0]
    owner, pos = np.nonzero(C.bits(mask))
    free = ~np.isin(pos, list(held))
    owner, pos = np.ascontiguousarray(owner[free], np.int32), np.ascontiguousarray(pos[free], np.uint8)
    hub = [owner, pos, mask.copy(), letters.copy()]
    seed = ctypes.c_uint64(int(rng.integers(2 ** 63)))

    def run(s):
        kit.so.swap_chain(C.SWEEPS * len(owner), len(owner), *[C.ptr(a) for a in s], C.ptr(ref), 1, ctypes.byref(seed))

    run(hub)
    values = []
    for _ in range(C.DRAWS):
        s = [a.copy() for a in hub]
        run(s)
        values.append(kit.contrast("plus", s[2], tables))
    return values


def one(job):
    repo, work, name, rep = job
    kit = C.Kit(repo, work)
    share = PLAN[name][0]
    rng = np.random.default_rng(C.seed_of("hexamer", name, rep))
    mask, letters = kit.reads("plus", rng, C.N, "uneven", 0.0, False, 0.0)
    ref = kit.geometry["plus"][0]
    for r in np.flatnonzero(rng.random(len(mask)) < share):
        for j in rng.choice(list(HEXAMER), int(rng.integers(2, 4)), replace=False):
            mask[r] |= np.uint64(1) << np.uint64(j)
            letters[r, j] = (ref[13 + j] + rng.integers(1, 4)) % 4
    keep = kit.select("plus", mask, letters)
    mask, letters = np.ascontiguousarray(mask[keep]), np.ascontiguousarray(letters[keep])
    tables = kit.tables("plus", mask)
    observed = kit.contrast("plus", mask, tables)
    out = {"scenario": name, "rep": rep, "C": observed, "kept": int(keep.sum())}
    for label, held in (("all", ()), ("held", HEXAMER)):
        values = null_values(kit, mask, letters, rng, tables, held)
        out[label] = {"reach": int(sum(v >= observed for v in values)), "mean": float(np.mean(values)),
                      "sd": float(np.std(values, ddof=1))}
    return out


if __name__ == "__main__":
    repo, work, out = str(Path(sys.argv[1]).resolve()), sys.argv[2], Path(sys.argv[3])
    budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 1e9
    done = set()
    if out.exists():
        done = {(d["scenario"], d["rep"]) for d in map(json.loads, out.read_text().splitlines())}
    jobs = [(repo, work, name, rep) for name, (_, n) in PLAN.items() for rep in range(n) if (name, rep) not in done]
    print(f"{len(done)} data sets already there, {len(jobs)} to run")
    start = time.time()
    with Pool(2) as pool, open(out, "a") as fh:
        for i in range(0, len(jobs), 8):
            if time.time() - start > budget:
                break
            for result in pool.map(one, jobs[i:i + 8]):
                fh.write(json.dumps(result) + "\n")
            fh.flush()
    rows = [json.loads(line) for line in out.read_text().splitlines()]
    print(f"stopped after {time.time() - start:.0f} s; {len(rows)} data sets in the file\n")
    print(f"{'scenario':14s} {'sets':>4s} {'mean C':>8s} | {'null':5s} {'rejected':>8s} {'null mean':>9s} {'null SD':>8s}")
    for name in PLAN:
        group = [r for r in rows if r["scenario"] == name]
        for label in ("all", "held"):
            if group:
                print(f"{name:14s} {len(group):4d} {sum(r['C'] for r in group) / len(group):8.4f} | {label:5s} "
                      f"{sum(r[label]['reach'] <= 4 for r in group) / len(group):8.1%} "
                      f"{sum(r[label]['mean'] for r in group) / len(group):9.4f} "
                      f"{sum(r[label]['sd'] for r in group) / len(group):8.4f}")
