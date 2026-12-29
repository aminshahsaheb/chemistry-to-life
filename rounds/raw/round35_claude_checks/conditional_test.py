"""Round 35: two null models for C on synthetic reads with a known truth.

    gcc -O3 -mpopcnt -shared -fPIC -o W/engine.so conditional_engine.c
    gcc -O3 -shared -fPIC -o W/edit_cost.so ../round33_claude_checks/edit_cost.c
    python3 -I conditional_test.py REPOSITORY W --check
    python3 -I conditional_test.py REPOSITORY W --run OUT.jsonl [--budget SECONDS]

"margins": the reads the S0-model rule keeps, redrawn with every read's number of substitutions and every
(position, letter) count held fixed (conditional_engine.c). No rate is supplied to it. Parallel method of Besag and
Clifford (1989): a hub some steps from the observed matrix, then independent chains from the hub.
"plug-in": products drawn with independent substitutions at the per-(position, letter) rates observed in all reads
before selection, as many as the data set holds, then taken through the same rule.

Both reject at 5% when at most 4 of 99 null draws reach the observed C = R0 - max(R1, R2). Synthetic reads only: a
diagnostic written for round 35, not a registered run, and not a choice of design.
"""
import ctypes
import hashlib
import itertools
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

N, DRAWS, SWEEPS, Q = 3000, 99, 2, 0.04           # reads per data set, null draws, moves per substitution, mean rate
LETTERS = "ACGT"
SCENARIOS = {            # name: (positional profile, read-factor sigma, copies per molecule, planted share, data sets)
    "uniform":        ("uniform", 0.0, False, 0.0, 500),
    "uneven":         ("uneven", 0.0, False, 0.0, 1000),
    "read-quality":   ("uneven", 0.8, False, 0.0, 1000),
    "duplicates":     ("uneven", 0.0, True, 0.0, 400),
    "planted-0.5":    ("uneven", 0.0, False, 0.005, 200),
    "planted-1":      ("uneven", 0.0, False, 0.01, 200),
    "planted-2":      ("uneven", 0.0, False, 0.02, 200),
}


def seed_of(*parts):
    return int.from_bytes(hashlib.sha256("|".join(map(str, ("R35",) + parts)).encode()).digest()[:8], "big")


class Kit:
    def __init__(self, repo, work):
        sys.path.insert(0, repo)
        from analysis import track_b_02_sets as S
        from analysis import within_triplet_test as W
        self.S, self.W = S, W
        self.so = ctypes.CDLL(str(Path(work).resolve() / "engine.so"))
        self.so.swap_chain.restype = ctypes.c_long
        self.so.swap_chain.argtypes = [ctypes.c_long, ctypes.c_int] + [ctypes.c_void_p] * 5 + [ctypes.c_int, ctypes.c_void_p]
        self.geometry = {}
        for strand in ("minus", "plus"):
            ref = np.array([LETTERS.index(c) for c in S.CORRECT[strand]], dtype=np.uint8)
            columns = np.arange(45) if strand == "minus" else np.r_[0:21, 27:45]     # window offsets in the statistic
            segments = None if strand == "minus" else W.PLUS39_SEGMENTS
            frames = []
            for shift in (0, 1, 2):
                blocks = W.make_blocks(len(columns), segments, 3, shift)
                words = np.array([sum(1 << int(columns[j]) for j in b) for b in blocks if len(b) > 1], dtype=np.uint64)
                frames.append((blocks, words))
            stat = ctypes.c_uint64(sum(1 << int(j) for j in columns))
            self.geometry[strand] = (ref, columns, stat, frames)

    # ---- reads ----
    def reads(self, strand, rng, n, profile, sigma_read, duplicates, planted):
        ref = self.geometry[strand][0]
        q = np.full(45, Q)
        if profile == "uneven":
            q = rng.lognormal(0, 0.7, 45)
            q *= Q / q.mean()
        molecules = n
        copies = None
        if duplicates:                                # 1 + Poisson(1) reads per molecule, cut at n reads
            copies = np.repeat(np.arange(n), 1 + rng.poisson(1.0, n))[:n]
            molecules = int(copies[-1]) + 1
        odds = q / (1 - q)
        if sigma_read:
            odds = odds * rng.lognormal(-sigma_read ** 2 / 2, sigma_read, molecules)[:, None]
        p = np.broadcast_to(odds / (1 + odds), (molecules, 45))
        hit = rng.random((molecules, 45)) < p
        if planted:                                   # two further substitutions inside one window triplet
            for r in np.flatnonzero(rng.random(molecules) < planted):
                start = 3 * int(rng.integers(15))
                hit[r, start + rng.choice(3, 2, replace=False)] = True
        letters = ((ref[13:58] + rng.integers(1, 4, (molecules, 45))) % 4).astype(np.uint8)
        letters[~hit] = 0
        mask = (hit.astype(np.uint64) << np.arange(45, dtype=np.uint64)).sum(1, dtype=np.uint64)
        if copies is not None:
            mask, letters = mask[copies], letters[copies]
        return np.ascontiguousarray(mask), np.ascontiguousarray(letters)

    def select(self, strand, mask, letters, unique=1):
        keep = np.zeros(len(mask), np.uint8)
        ref = self.geometry[strand][0]
        self.so.select_rows(ctypes.c_int(len(mask)), ptr(mask), ptr(letters), ptr(ref), ctypes.c_int(unique), ptr(keep))
        return keep.astype(bool)

    # ---- statistic ----
    def tables(self, strand, mask):
        """E(within-block pairs | k) for the three frames, from the column rates of these reads."""
        columns, frames = self.geometry[strand][1], self.geometry[strand][3]
        X = bits(mask)[:, columns]
        w = self.W.position_weights(X)
        kmax = int(bits(mask).sum(1).max())
        return [np.ascontiguousarray(self.W.block_pair_moments(w, blocks, kmax)[0]) for blocks, _ in frames]

    def contrast(self, strand, mask, tables):
        stat, frames = self.geometry[strand][2], self.geometry[strand][3]
        ratio = []
        for (_, words), table in zip(frames, tables):
            obs, exp = ctypes.c_double(), ctypes.c_double()
            self.so.pair_totals(ctypes.c_int(len(mask)), ptr(mask), stat, ctypes.c_int(len(words)), ptr(words),
                                ptr(table), ctypes.byref(obs), ctypes.byref(exp))
            ratio.append(obs.value / exp.value)
        return ratio[0] - max(ratio[1], ratio[2])

    # ---- null draws ----
    def margins_null(self, strand, mask, letters, rng, draws, unique=1):
        ref = self.geometry[strand][0]
        X = bits(mask)
        owner, pos = np.nonzero(X)
        owner, pos = np.ascontiguousarray(owner, np.int32), np.ascontiguousarray(pos, np.uint8)
        state = [owner, pos, mask.copy(), letters.copy()]
        seed = ctypes.c_uint64(int(rng.integers(2 ** 63)))
        steps = SWEEPS * len(owner)

        def run(s):
            self.so.swap_chain(steps, len(owner), ptr(s[0]), ptr(s[1]), ptr(s[2]), ptr(s[3]), ptr(ref), unique,
                               ctypes.byref(seed))

        run(state)                                   # the hub
        out = []
        for _ in range(draws):
            s = [a.copy() for a in state]
            run(s)
            out.append(s)
        return out

    def plugin_null(self, strand, mask, letters, rng, draws, unique=1):
        ref = self.geometry[strand][0]
        X = bits(mask)
        rate = np.stack([(X & (letters == c)).mean(0) for c in range(4)])            # letter x position
        cum = rate.cumsum(0)
        for _ in range(draws):
            u = rng.random((len(mask), 45))
            letter = (u[:, :, None] >= cum.T[None]).sum(2)                           # 4 = no substitution
            hit = letter < 4
            new = np.ascontiguousarray(np.where(hit, letter, 0), dtype=np.uint8)
            word = np.ascontiguousarray((hit.astype(np.uint64) << np.arange(45, dtype=np.uint64)).sum(1, dtype=np.uint64))
            keep = self.select(strand, word, new, unique)
            yield np.ascontiguousarray(word[keep])


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def bits(mask):
    return ((mask[:, None] >> np.arange(45, dtype=np.uint64)) & 1).astype(bool)


def one(job):
    repo, work, name, rep = job
    kit = Kit(repo, work)
    profile, sigma, duplicates, planted, _ = SCENARIOS[name]
    strand = "minus" if rep % 2 == 0 else "plus"
    rng = np.random.default_rng(seed_of(name, rep))
    mask, letters = kit.reads(strand, rng, N, profile, sigma, duplicates, planted)
    keep = kit.select(strand, mask, letters)
    kept, kept_letters = np.ascontiguousarray(mask[keep]), np.ascontiguousarray(letters[keep])
    tables = kit.tables(strand, kept)                # margins fixed, so the column rates are the same in every draw
    observed = kit.contrast(strand, kept, tables)
    reach = {}
    null = [kit.contrast(strand, s[2], tables) for s in kit.margins_null(strand, kept, kept_letters, rng, DRAWS)]
    reach["margins"] = (int(sum(c >= observed for c in null)), float(np.mean(null)), float(np.std(null, ddof=1)))
    null = [kit.contrast(strand, m, kit.tables(strand, m)) for m in kit.plugin_null(strand, mask, letters, rng, DRAWS)]
    reach["plug-in"] = (int(sum(c >= observed for c in null)), float(np.mean(null)), float(np.std(null, ddof=1)))
    return {"scenario": name, "rep": rep, "strand": strand, "kept": int(keep.sum()), "C": observed,
            **{k: {"reach": v[0], "mean": v[1], "sd": v[2]} for k, v in reach.items()}}


# ---- checks of the parts ----
def check(repo, work):
    kit = Kit(repo, work)
    full = ctypes.CDLL(str(Path(work).resolve() / "edit_cost.so"))
    rng = np.random.default_rng(seed_of("check"))
    total = different = refused = 0
    for strand in ("minus", "plus"):
        ref = kit.geometry[strand][0]
        for q in (0.04, 0.12, 0.3):
            mask, letters = kit.reads(strand, rng, 20000, "uneven" if q == 0.04 else "uniform", 0.8, False, 0.0)
            if q != 0.04:
                hit = rng.random((20000, 45)) < q
                letters = np.ascontiguousarray(np.where(hit, (ref[13:58] + rng.integers(1, 4, (20000, 45))) % 4, 0), np.uint8)
                mask = np.ascontiguousarray((hit.astype(np.uint64) << np.arange(45, dtype=np.uint64)).sum(1, dtype=np.uint64))
            # half of the rows get a segment shifted by one letter: the pattern of a compensating indel pair
            for r in range(0, 20000, 2):
                a, b = sorted(int(x) for x in rng.choice(np.arange(45), 2, replace=False))
                for j in range(a, b + 1):
                    letter = ref[13 + j + 1]
                    bit = np.uint64(1) << np.uint64(j)
                    mask[r] = mask[r] | bit if letter != ref[13 + j] else mask[r] & ~bit
                    letters[r, j] = letter if letter != ref[13 + j] else 0
            reads = np.tile(ref, (20000, 1))
            reads[:, 13:58] = np.where(bits(mask), letters, reads[:, 13:58])
            reads = np.ascontiguousarray(reads, np.uint8)
            cost, ways = np.zeros(20000, np.int16), np.zeros(20000, np.uint8)
            full.edit_cost_ways(ptr(reads), ctypes.c_int(20000), ctypes.c_int(74), ptr(ref), ptr(cost), ptr(ways))
            k = bits(mask).sum(1)
            for unique, want in ((0, cost == k), (1, (cost == k) & (ways == 1))):
                got = kit.select(strand, mask, letters, unique)
                total += len(got)
                different += int((got != want).sum())
                refused += int((~want).sum())
    print(f"selection, banded routine against the full one: {total} decisions ({refused} refusals), {different} different")

    total = different = 0
    for strand in ("minus", "plus"):
        ref = kit.geometry[strand][0]
        mask, letters = kit.reads(strand, rng, 1500, "uneven", 0.8, False, 0.02)
        for unique in (0, 1):
            got = kit.select(strand, mask, letters, unique)
            for m, l, g in zip(bits(mask), letters, got):
                record = ref.copy()
                record[13:58] = np.where(m, l, record[13:58])
                cls = kit.S.classify(kit.S.rc_dna("".join(LETTERS[x] for x in record)), strand)
                total += 1
                different += ((cls.s0_model if unique else cls.s0_anchor) == "in") != bool(g)
    print(f"selection against classify() of the repository: {total} decisions, {different} different")

    largest = 0.0
    for strand in ("minus", "plus"):
        for planted in (0.0, 0.05):
            mask, letters = kit.reads(strand, rng, 5000, "uneven", 0.8, False, planted)
            kept = np.ascontiguousarray(mask[kit.select(strand, mask, letters)])
            X = bits(kept)
            if strand == "plus":
                X = kit.W.plus_matrix(X)[0]
                scan = kit.W.frame_scan(X, segments=kit.W.PLUS39_SEGMENTS)
            else:
                scan = kit.W.frame_scan(X)
            r = [scan[s]["ratio"] for s in (0, 1, 2)]
            largest = max(largest, abs(kit.contrast(strand, kept, kit.tables(strand, kept)) - (r[0] - max(r[1:]))))
    print(f"C against frame_scan of the repository: largest difference {largest:.1e}")

    kept_ok = True
    for strand in ("minus", "plus"):
        mask, letters = kit.reads(strand, rng, 4000, "uneven", 0.8, False, 0.02)
        keep = kit.select(strand, mask, letters)
        mask, letters = np.ascontiguousarray(mask[keep]), np.ascontiguousarray(letters[keep])
        margin = lambda m, l: (bits(m).sum(1).tolist(), [int((bits(m) & (l == c)).sum(0)[j]) for c in range(4) for j in range(45)])
        for s in kit.margins_null(strand, mask, letters, rng, 3):
            kept_ok &= margin(s[2], s[3]) == margin(mask, letters) and bool(kit.select(strand, s[2], s[3]).all())
            kept_ok &= bool((s[2] != mask).any())
    print(f"chain: margins unchanged, every read still selected, matrix changed: {kept_ok}")

    # Uniformity on a case small enough to list: four reads with 2, 2, 1, 1 substitutions at three positions.
    ref = kit.geometry["minus"][0]
    letter_at = {j: int((ref[13 + j] + 1) % 4) for j in (2, 20, 40)}
    start = [(2, 20), (2, 40), (20,), (2,)]
    mask = np.array([sum(1 << j for j in row) for row in start], dtype=np.uint64)
    letters = np.zeros((4, 45), np.uint8)
    for r, row in enumerate(start):
        for j in row:
            letters[r, j] = letter_at[j]
    column = {j: sum(j in row for row in start) for j in letter_at}
    wanted = set()
    for rows in itertools.product(*[list(itertools.combinations(sorted(letter_at), len(row))) for row in start]):
        if all(sum(j in row for row in rows) == column[j] for j in letter_at):
            wanted.add(tuple(sum(1 << j for j in row) for row in rows))
    owner, pos = np.nonzero(bits(mask))
    owner, pos = np.ascontiguousarray(owner, np.int32), np.ascontiguousarray(pos, np.uint8)
    seed, seen = ctypes.c_uint64(1), {}
    for _ in range(200_000):
        kit.so.swap_chain(25, len(owner), ptr(owner), ptr(pos), ptr(mask), ptr(letters), ptr(ref), 1, ctypes.byref(seed))
        seen[tuple(int(m) for m in mask)] = seen.get(tuple(int(m) for m in mask), 0) + 1
    share = np.array([seen.get(m, 0) for m in wanted]) / 200_000
    print(f"uniformity: {len(wanted)} matrices have these margins, {len(set(seen) - wanted)} others visited, "
          f"share times {len(wanted)} between {share.min() * len(wanted):.3f} and {share.max() * len(wanted):.3f}")


if __name__ == "__main__":
    repo, work = str(Path(sys.argv[1]).resolve()), sys.argv[2]
    if "--check" in sys.argv:
        check(repo, work)
        sys.exit()
    out = Path(sys.argv[sys.argv.index("--run") + 1])
    budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 1e9
    done = set()
    if out.exists():
        done = {(d["scenario"], d["rep"]) for d in map(json.loads, out.read_text().splitlines())}
    jobs = [(repo, work, name, rep) for name, spec in SCENARIOS.items() for rep in range(spec[4]) if (name, rep) not in done]
    print(f"{len(done)} data sets already there, {len(jobs)} to run")
    start = time.time()
    with Pool(2) as pool, open(out, "a") as fh:
        for i in range(0, len(jobs), 8):
            if time.time() - start > budget:
                break
            for result in pool.map(one, jobs[i:i + 8]):
                fh.write(json.dumps(result) + "\n")
            fh.flush()
    print(f"stopped after {time.time() - start:.0f} s; {sum(1 for _ in open(out))} data sets in the file")
