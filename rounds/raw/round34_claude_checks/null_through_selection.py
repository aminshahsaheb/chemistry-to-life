"""Round 34: is Z_C, as GPT defines it, centred when every error is an independent substitution?

    gcc -O3 -shared -fPIC -o W/edit_cost.so ../round33_claude_checks/edit_cost.c
    python3 -I null_through_selection.py REPOSITORY W/edit_cost.so OUT.jsonl [--budget SECONDS] [--check]

One data set = N products of the reference with independent substitutions in the 45 window positions (the primer
sites stay exact, so every record passes the authors' filter), put through the S0-model and S0-anchor rules, then
Z_C = (C - mean(C_b)) / SD(C_b) with conditional-Bernoulli draws of the selected matrix (rates fitted anew in each
draw by the repository's frame_scan). "all" is the matrix before selection, the control: its Z_C should be centred on
0. C = R0 - max(R1, R2). Synthetic reads only; a diagnostic written after the proposal was received, not a
registered run. Results are appended to OUT.jsonl; a data set already there is not run again.

--check compares the fast selection with classify() of analysis/track_b_02_sets.py, record by record.
"""
import ctypes
import hashlib
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

RATES = (0.005, 0.02, 0.05)
PLAN = {50_000: (10, 199), 400_000: (3, 99)}          # N: (data sets per strand and rate, draws per set)
LETTERS = "ACGT"


def seed_of(*parts):
    return int.from_bytes(hashlib.sha256("|".join(map(str, ("R34",) + parts)).encode()).digest()[:8], "big")


def load(repo, lib):
    sys.path.insert(0, repo)
    from analysis import track_b_02_sets as S
    from analysis import within_triplet_test as W
    so = ctypes.CDLL(str(Path(lib).resolve()))          # edit_cost_ways() of edit_cost.c, round 33
    return S, W, so


def draw_products(S, strand, q, n, rng):
    """N x 74 array of letter codes: the reference with substitutions at rate q in the window [13, 58)."""
    ref = np.array([LETTERS.index(c) for c in S.CORRECT[strand]], dtype=np.uint8)
    reads = np.tile(ref, (n, 1))
    hit = rng.random((n, 45)) < q
    shift = rng.integers(1, 4, size=(n, 45), dtype=np.uint8)
    reads[:, 13:58] = np.where(hit, (reads[:, 13:58] + shift) % 4, reads[:, 13:58])
    return ref, reads, hit


def memberships(so, ref, reads, hit):
    """Which reads S0-model and S0-anchor keep. A read with at most one substitution has the diagonal as its only
    optimal alignment; the others go through the compiled cost-and-path-count routine."""
    k = hit.sum(1)
    anchor, model = np.ones(len(reads), bool), np.ones(len(reads), bool)
    at = np.flatnonzero(k >= 2)
    hard = np.ascontiguousarray(reads[at], dtype=np.uint8)
    cost, ways = np.zeros(len(at), np.int16), np.zeros(len(at), np.uint8)      # ways is capped at 2
    pointer = lambda x: x.ctypes.data_as(ctypes.c_void_p)
    so.edit_cost_ways(pointer(hard), ctypes.c_int(len(at)), ctypes.c_int(74), pointer(ref), pointer(cost), pointer(ways))
    anchor[at] = cost == k[at]
    model[at] = (cost == k[at]) & (ways == 1)
    return model, anchor


def contrast(W, X, strand):
    if strand == "plus":
        X = W.plus_matrix(X)[0]
        scan = W.frame_scan(X, segments=W.PLUS39_SEGMENTS)
    else:
        scan = W.frame_scan(X)
    r = [scan[s]["ratio"] for s in (0, 1, 2)]
    return r[0], r[0] - max(r[1], r[2])


def z_of(W, X, strand, draws, rng):
    r0, c = contrast(W, X, strand)
    w, k = W.position_weights(X), X.sum(1)          # all 45 window positions, the hexamer of (+) included
    null = np.array([contrast(W, W.sample_conditional_bernoulli(w, k, rng), strand)[1] for _ in range(draws)])
    return {"R0": float(r0), "C": float(c), "Z": float((c - null.mean()) / null.std(ddof=1)), "reads": int(len(X))}


def one(job):
    repo, lib, strand, q, n, rep, draws = job
    S, W, so = load(repo, lib)
    rng = np.random.default_rng(seed_of(strand, q, n, rep))
    ref, reads, hit = draw_products(S, strand, q, n, rng)
    model, anchor = memberships(so, ref, reads, hit)
    out = {"strand": strand, "q": q, "N": n, "rep": rep, "draws": draws}
    for name, keep in (("all", np.ones(n, bool)), ("S0-model", model), ("S0-anchor", anchor)):
        out[name] = z_of(W, hit[keep], strand, draws, rng)
    return out


def check(repo, lib):
    """The fast selection against classify() itself, on 3,000 records per strand and rate."""
    S, W, so = load(repo, lib)
    total = different = 0
    for strand in ("minus", "plus"):
        for q in RATES:
            ref, reads, hit = draw_products(S, strand, q, 3000, np.random.default_rng(seed_of("check", strand, q)))
            model, anchor = memberships(so, ref, reads, hit)
            for row, m, a in zip(reads, model, anchor):
                got = S.classify(S.rc_dna("".join(LETTERS[x] for x in row)), strand)
                total += 2
                different += (got.s0_model == "in") != bool(m)
                different += (got.s0_anchor == "in") != bool(a)
            print(f"{strand} q={q}: 3000 records, S0-model keeps {model.mean():.4f}, S0-anchor {anchor.mean():.4f}")
    print(f"{total} memberships compared with classify(), {different} different")


if __name__ == "__main__":
    repo, lib, out = str(Path(sys.argv[1]).resolve()), sys.argv[2], Path(sys.argv[3])
    if "--check" in sys.argv:
        check(repo, lib)
        sys.exit()
    budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 1e9
    done = set()
    if out.exists():
        done = {tuple(json.loads(line)[k] for k in ("strand", "q", "N", "rep")) for line in out.read_text().split("\n") if line}
    jobs = [(repo, lib, strand, q, n, rep, draws) for n, (reps, draws) in PLAN.items() for rep in range(reps)
            for strand in ("minus", "plus") for q in RATES if (strand, q, n, rep) not in done]
    print(f"{len(done)} data sets already there, {len(jobs)} to run")
    start = time.time()
    with Pool(2) as pool, open(out, "a") as fh:
        for i in range(0, len(jobs), 2):
            if time.time() - start > budget:
                break
            for result in pool.map(one, jobs[i:i + 2]):
                fh.write(json.dumps(result) + "\n")
            fh.flush()
    print(f"stopped after {time.time() - start:.0f} s; {sum(1 for _ in open(out))} data sets in the file")
