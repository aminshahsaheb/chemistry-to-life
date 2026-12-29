"""Round 35: one chain per file for both primary sets.

    python3 -I conditional_joint.py REPOSITORY W OUT.jsonl [--budget SECONDS]

Separate chains for S0-model and S0-anchor give null draws that are independent between the two sets, although the
observed values come from overlapping reads, so a maximum over both is not calibrated exactly. Here the chain runs on
the S0-anchor reads only, given their margins, and both statistics are functions of each drawn matrix: C of the whole
matrix (anchor) and C of those of its reads that also pass S0-model. Both are exchangeable with the observed pair under
independent substitutions. Each is standardised with mean and SD over the observed and the 99 drawn matrices together,
M is the larger of the two, and the data set is rejected when at most 4 drawn matrices reach the observed M.
Synthetic reads only; a diagnostic written after conditional_test.py had been run, not a registered run.
"""
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import conditional_test as C  # noqa: E402

PLAN = {"uneven": 600, "read-quality": 600, "planted-1": 200, "planted-2": 200}


def one(job):
    repo, work, name, rep = job
    kit = C.Kit(repo, work)
    profile, sigma, duplicates, planted, _ = C.SCENARIOS[name]
    strand = "minus" if rep % 2 == 0 else "plus"
    rng = np.random.default_rng(C.seed_of("joint", name, rep))
    mask, letters = kit.reads(strand, rng, C.N, profile, sigma, duplicates, planted)
    keep = kit.select(strand, mask, letters, 0)
    anchor, anchor_letters = np.ascontiguousarray(mask[keep]), np.ascontiguousarray(letters[keep])
    fixed = kit.tables(strand, anchor)

    def pair(m, l):
        model = np.ascontiguousarray(m[kit.select(strand, m, l, 1)])
        return kit.contrast(strand, model, kit.tables(strand, model)), kit.contrast(strand, m, fixed)

    values = [pair(anchor, anchor_letters)]
    values += [pair(s[2], s[3]) for s in kit.margins_null(strand, anchor, anchor_letters, rng, C.DRAWS, 0)]
    values = np.array(values)
    z = (values - values.mean(0)) / values.std(0, ddof=1)
    largest = z.max(1)
    return {"scenario": name, "rep": rep, "strand": strand, "reach": int((largest[1:] >= largest[0]).sum()),
            "reach_model": int((z[1:, 0] >= z[0, 0]).sum()), "reach_anchor": int((z[1:, 1] >= z[0, 1]).sum()),
            "correlation": float(np.corrcoef(z[1:, 0], z[1:, 1])[0, 1])}


if __name__ == "__main__":
    repo, work, out = str(Path(sys.argv[1]).resolve()), sys.argv[2], Path(sys.argv[3])
    budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 1e9
    done = set()
    if out.exists():
        done = {(d["scenario"], d["rep"]) for d in map(json.loads, out.read_text().splitlines())}
    jobs = [(repo, work, name, rep) for name, n in PLAN.items() for rep in range(n) if (name, rep) not in done]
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
    print(f"{'scenario':13s} {'sets':>4s} {'max of both':>11s} {'S0-model':>9s} {'S0-anchor':>9s} {'mean corr. of the two':>22s}")
    for name in PLAN:
        group = [r for r in rows if r["scenario"] == name]
        if group:
            share = lambda key: sum(r[key] <= 4 for r in group) / len(group)
            print(f"{name:13s} {len(group):4d} {share('reach'):11.1%} {share('reach_model'):9.1%} "
                  f"{share('reach_anchor'):9.1%} {sum(r['correlation'] for r in group) / len(group):22.2f}")
