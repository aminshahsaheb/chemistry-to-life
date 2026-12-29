"""Round 35: compare GPT's program for R0, R1, R2, C with the repository's statistic on data made after it arrived.

    python3 -I blind_r012.py REPOSITORY GPT_PROGRAM WORK_FOLDER [--mutant]

WORK_FOLDER must be a new, empty folder. The script writes the input table there, copies GPT's program into a
sub-folder of its own, runs it with `python3 -I`, computes the same numbers with `analysis/within_triplet_test.py`
and prints the comparison. The seed is taken from the sha256 of GPT's program, so neither side chose it.
--mutant replaces the repository's frame definition by one that keeps the incomplete blocks at the ends; it shows
that the data can tell two definitions apart.
"""
import csv
import hashlib
import io
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

SEGMENTS45 = None                       # filled from the repository module
PLUS_HEX = range(21, 27)


def sparse(rng, n, q):
    """n reads with independent errors at the 45 position rates q."""
    return rng.random((n, 45)) < q


def profile(rng, mean, sigma=0.7):
    v = rng.lognormal(0, sigma, 45)
    return np.minimum(v / v.mean() * mean, 0.9)


def plant(rng, x, fraction, starts):
    """Set two of three consecutive positions in a fraction of the reads; starts are the block starts."""
    at = np.flatnonzero(rng.random(len(x)) < fraction)
    s = rng.choice(np.asarray(starts), size=len(at))
    pair = np.array([(0, 1), (0, 2), (1, 2)])[rng.integers(0, 3, len(at))]
    x[at, s + pair[:, 0]] = True
    x[at, s + pair[:, 1]] = True
    return x


def frame_starts(strand, shift):
    segments = [(0, 45)] if strand == "minus" else [(0, 21), (27, 45)]
    return [i for a, b in segments for i in range(a + shift, b - 2, 3)]


def make_groups(rng):
    groups = {}
    for strand in ("minus", "plus"):
        g = lambda name, x: groups.__setitem__((strand, name), x)
        g("uniform-low", sparse(rng, 20000, np.full(45, 0.015)))
        g("uneven-mid", sparse(rng, 50000, profile(rng, 0.04)))
        g("uneven-high", sparse(rng, 3000, profile(rng, 0.2, 1.5)))
        for shift in (0, 1, 2):
            g(f"planted-shift{shift}", plant(rng, sparse(rng, 8000, profile(rng, 0.03)), 0.05, frame_starts(strand, shift)))
        # errors gathered on the positions that fall outside the full blocks of the shifted frames
        ends = [0, 1, 2, 18, 19, 20, 27, 28, 29, 42, 43, 44]
        x = sparse(rng, 5000, np.full(45, 0.02))
        x[np.ix_(np.flatnonzero(rng.random(5000) < 0.2), ends)] |= rng.random((1, len(ends))) < 0.6
        x[:, ends] |= rng.random((5000, len(ends))) < 0.08
        g("ends-heavy", x)
        g("hexamer-heavy", sparse(rng, 4000, np.where(np.isin(np.arange(45), PLUS_HEX), 0.5, 0.03)))
        x = sparse(rng, 3000, np.full(45, 0.05))
        x[:, [3, 4, 30]] = False                       # positions with no error at all (lower clip)
        x[:, [10, 11]] = True                          # positions with an error in every read (upper clip)
        g("clipped", x)
        x = sparse(rng, 400, np.full(45, 0.05))
        x[::7] = rng.random((len(x[::7]), 45)) < 0.85  # reads with very many errors
        g("many-errors", x)
        x = np.zeros((500, 45), bool)
        x[np.arange(500), rng.integers(0, 45, 500)] = True
        g("one-error-each", x)                         # no pair possible: not estimable
        g("single-read", sparse(rng, 1, np.full(45, 0.2)))
    return groups


def reference(W, strand, x):
    if strand == "plus":
        matrix, segments = np.delete(x, list(PLUS_HEX), axis=1), W.PLUS39_SEGMENTS
    else:
        matrix, segments = x, None
    scan = W.frame_scan(matrix, segments=segments)
    r = [scan[s]["ratio"] for s in (0, 1, 2)]
    c = r[0] - max(r[1], r[2]) if all(np.isfinite(r)) else float("nan")
    return [len(x)] + r + [c]


def main():
    repo, program, work = (Path(a).resolve() for a in sys.argv[1:4])
    sys.path.insert(0, str(repo))
    from analysis import within_triplet_test as W
    if "--mutant" in sys.argv:
        def blocks(P=45, segments=None, size=3, shift=0):
            out = []
            for a, b in segments or [(0, P)]:
                if shift:
                    out.append(list(range(a, a + shift)))
                out += [list(range(i, min(i + size, b))) for i in range(a + shift, b, size)]
            return out
        W.make_blocks = blocks
    if work.exists() and any(work.iterdir()):
        sys.exit("the work folder is not empty")
    (work / "program").mkdir(parents=True)
    copy = work / "program" / program.name
    shutil.copyfile(program, copy)
    digest = hashlib.sha256(copy.read_bytes()).hexdigest()
    rng = np.random.default_rng(int(hashlib.sha256(("round35-blind|" + digest).encode()).hexdigest()[:32], 16))
    groups = make_groups(rng)
    table = work / "reads.tsv"
    with open(table, "w") as out:
        for (strand, name), x in groups.items():
            out.write("".join(f"{strand}\t{name}\t{''.join('1' if v else '0' for v in row)}\n" for row in x))
    done = subprocess.run([sys.executable, "-I", str(copy), "--input", str(table)], capture_output=True, text=True,
                          cwd=work, check=True)
    theirs = {(r[0], r[1]): r[2:] for r in csv.reader(io.StringIO(done.stdout)) if r[0] != "strand"}
    print(f"program sha256 {digest}")
    print(f"input sha256   {hashlib.sha256(table.read_bytes()).hexdigest()}  ({sum(map(len, groups.values()))} reads, "
          f"{len(groups)} groups)")
    print(f"definition     {'MUTANT (incomplete end blocks kept)' if '--mutant' in sys.argv else 'repository'}")
    print("strand set               N        R0(repo)      R1(repo)      R2(repo)       C(repo)   largest |difference|")
    worst, different = 0.0, 0
    for key in sorted(groups):
        ref = reference(W, key[0], groups[key])
        got = theirs.pop(key)
        deltas = []
        bad = int(got[0]) != ref[0]
        for value, text in zip(ref[1:], got[1:]):
            if not np.isfinite(value) or text == "NA":
                bad |= np.isfinite(value) or text != "NA"
            else:
                deltas.append(abs(value - float(text)) / max(1.0, abs(value)))
        gap = max(deltas, default=0.0)
        worst = max(worst, gap)
        bad |= gap > 1e-9
        different += bad
        shown = "".join(f"{v:14.8f}" if np.isfinite(v) else f"{'NA':>14s}" for v in ref[1:])
        print(f"{key[0]:6s} {key[1]:16s} {ref[0]:6d}{shown}   {gap:.1e}{'   DIFFERENT' if bad else ''}")
    print(f"groups in the program's output only: {len(theirs)}")
    print(f"groups compared: {len(groups)}, different: {different}, largest difference: {worst:.1e} "
          f"(relative above 1, absolute below; a group differs above 1e-9 or if NA does not match)")


if __name__ == "__main__":
    main()
