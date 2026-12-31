"""Round 36: shared pieces of the checks — synthetic reads, the compiled engine, and the decision rules."""
import ctypes
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
HEXAMER = range(21, 27)
LETTERS = "ACGT"


def seed_of(*parts):
    return int.from_bytes(hashlib.sha256("|".join(map(str, ("R36",) + parts)).encode()).digest()[:8], "big")


def records(path):
    """The JSON lines of a result file, gzipped or not."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        return [json.loads(line) for line in fh]


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


class Engine:
    def __init__(self, repo, work):
        sys.path.insert(0, str(repo))
        from analysis import track_b_02_sets as S
        from analysis import within_triplet_test as W
        self.S, self.W = S, W
        so = ctypes.CDLL(str(Path(work).resolve() / "rule.so"))
        so.run_states.restype = ctypes.c_long
        so.run_states.argtypes = [ctypes.c_int] + [ctypes.c_void_p] * 3 + [ctypes.c_uint64] + [ctypes.c_void_p] * 2 + [
            ctypes.c_uint64, ctypes.c_double, ctypes.c_int, ctypes.c_uint64, ctypes.c_int] + [ctypes.c_void_p] * 3
        so.select_full.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int,
                                   ctypes.c_void_p]
        so.set_sites.argtypes = [ctypes.c_int] + [ctypes.c_void_p] * 3
        so.swap_full.restype = ctypes.c_long
        so.swap_full.argtypes = [ctypes.c_long, ctypes.c_int] + [ctypes.c_void_p] * 5 + [ctypes.c_int, ctypes.c_void_p]
        so.frame_ratios.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint64] + [ctypes.c_void_p] * 3
        self.so = so
        self.geometry, self.sites = {}, {}
        for strand in ("minus", "plus"):
            ref = np.array([LETTERS.index(c) for c in S.CORRECT[strand]], dtype=np.uint8)
            columns = np.arange(45) if strand == "minus" else np.r_[0:21, 27:45]
            segments = None if strand == "minus" else W.PLUS39_SEGMENTS
            nb = np.zeros(3, np.int32)
            blocks = np.zeros((3, 45), np.uint64)
            for shift in (0, 1, 2):
                frame = W.make_blocks(len(columns), segments, 3, shift)
                nb[shift] = len(frame)
                for i, b in enumerate(frame):
                    blocks[shift, i] = sum(1 << int(columns[j]) for j in b)
            stat = sum(1 << int(j) for j in columns)
            triplets = [[int(columns[j]) for j in b] for b in W.make_blocks(len(columns), segments, 3, 0) if len(b) == 3]
            self.geometry[strand] = (ref, stat, nb, np.ascontiguousarray(blocks), triplets)
            self.sites[strand] = self._second_sites(strand)

    def _second_sites(self, strand):
        """(cover, need, letters) of every other place where the window can write rc(LEFT) or rc(RIGHT)."""
        product = self.S.CORRECT[strand]
        cover, need, letters = [], [], []
        for site in (self.S.rc_dna(self.S.LEFT), self.S.rc_dna(self.S.RIGHT)):
            for start in range(len(product) - len(site) + 1):
                c, n, row, possible = 0, 0, np.zeros(45, np.uint8), True
                for i, want in enumerate(site):
                    j = start + i - 13
                    if 0 <= j < 45:
                        c |= 1 << j
                    if product[start + i] != want:
                        if 0 <= j < 45:
                            n |= 1 << j
                            row[j] = LETTERS.index(want)
                        else:
                            possible = False
                if possible and n:
                    cover.append(c)
                    need.append(n)
                    letters.append(row)
        return (np.array(cover, np.uint64), np.array(need, np.uint64), np.ascontiguousarray(np.array(letters)))

    def set_sites(self, strand):
        cover, need, letters = self.sites[strand]
        self.so.set_sites(len(cover), ptr(cover), ptr(need), ptr(letters))

    def reads(self, strand, rng, n, rate=0.04, profile=0.7, quality=0.0, planted=0.0, copies=None, damaged_hexamer=0.0):
        """n reads as (mask, letters). profile, quality: sigma of the lognormal position and read factors of the odds.
        planted: share of molecules with two further substitutions inside one triplet of the true frame.
        copies: None, or a function (rng, number) -> reads per molecule. damaged_hexamer: share of molecules with all
        six hexamer positions substituted, independent of everything else."""
        ref, _, _, _, triplets = self.geometry[strand]
        q = np.exp(profile * rng.standard_normal(45))
        q *= rate / q.mean()
        odds = q / (1 - q)
        owners = None
        molecules = n
        if copies is not None:
            owners = np.repeat(np.arange(n), copies(rng, n))[:n]
            molecules = int(owners[-1]) + 1
        if quality:
            odds = odds * np.exp(quality * rng.standard_normal(molecules) - quality ** 2 / 2)[:, None]
        hit = rng.random((molecules, 45)) < np.broadcast_to(odds / (1 + odds), (molecules, 45))
        if planted:
            for r in np.flatnonzero(rng.random(molecules) < planted):
                block = triplets[int(rng.integers(len(triplets)))]
                hit[r, rng.choice(block, 2, replace=False)] = True
        if damaged_hexamer:
            hit[np.ix_(rng.random(molecules) < damaged_hexamer, list(HEXAMER))] = True
        letters = ((ref[13:58] + rng.integers(1, 4, (molecules, 45))) % 4).astype(np.uint8)
        letters[~hit] = 0
        mask = (hit.astype(np.uint64) << np.arange(45, dtype=np.uint64)).sum(1, dtype=np.uint64)
        if owners is not None:
            mask, letters = mask[owners], letters[owners]
        return np.ascontiguousarray(mask), np.ascontiguousarray(letters)

    def select(self, strand, mask, letters, unique):
        keep = np.zeros(len(mask), np.uint8)
        self.set_sites(strand)
        self.so.select_full(len(mask), ptr(mask), ptr(letters), ptr(self.geometry[strand][0]), unique, ptr(keep))
        return keep.astype(bool)

    def ratios(self, strand, mask):
        _, stat, nb, blocks, _ = self.geometry[strand]
        out = np.zeros(3)
        self.so.frame_ratios(len(mask), ptr(mask), None, stat, ptr(nb), ptr(blocks), ptr(out))
        return out

    def states(self, strand, mask, letters, seed, draws, sweeps=2.0, hold_hexamer=False, min_k=4):
        """Run the test on the S0-anchor reads of (mask, letters). Returns ratios[draws+1, set, frame] with set 0 =
        S0-model and 1 = S0-anchor, identical-pair counts, and the number of S0-anchor reads with >= min_k."""
        ref, stat, nb, blocks, _ = self.geometry[strand]
        keep = self.select(strand, mask, letters, 0)
        mask, letters = np.ascontiguousarray(mask[keep]), np.ascontiguousarray(letters[keep])
        movable = (1 << 45) - 1
        if hold_hexamer and strand == "plus":
            movable = stat
        ratios = np.zeros((draws + 1, 2, 3))
        collisions = np.zeros(draws + 1)
        sizes = np.zeros(draws + 1, np.int32)
        self.set_sites(strand)
        self.so.run_states(len(mask), ptr(mask), ptr(letters), ptr(ref), stat, ptr(nb), ptr(blocks), movable, sweeps,
                           draws, seed % (1 << 64), min_k, ptr(ratios), ptr(collisions), ptr(sizes))
        k = ((mask[:, None] >> np.arange(45, dtype=np.uint64)) & 1).sum(1)
        return ratios, collisions, int(((k >= min_k) & (k <= 32)).sum()), sizes


# ---- decision rules; all are symmetric functions of the draws+1 states, so each rank p-value is valid ----
def _rank_p(t):
    return float((1 + np.sum(t[1:] >= t[0])) / len(t))


def _standardised(c, eligible):
    z = np.full(c.shape, -np.inf)
    for s in range(c.shape[1]):
        sd = c[:, s].std(ddof=1)
        if sd > 0:
            use = eligible[:, s]
            z[use, s] = (c[use, s] - c[:, s].mean()) / sd
    return z.max(1)


def scores(ratios):
    """The statistic T of three rules for one file, one value per state (state 0 observed).
    gpt:     C = R0 - max(R1, R2); a set counts when R0 > its mean R0 and C > 0 (GPT, round-35 reply).
    no-gate: the same C, no sign condition.
    centred: every frame divided by its own mean over the states, D = R / mean R; C' = D0 - max(D1, D2);
             a set counts when D0 > 1 and C' > 0."""
    r0 = ratios[:, :, 0]
    c = r0 - np.maximum(ratios[:, :, 1], ratios[:, :, 2])
    d = ratios / ratios.mean(0, keepdims=True)
    c2 = d[:, :, 0] - np.maximum(d[:, :, 1], d[:, :, 2])
    return {"gpt": _standardised(c, (r0 > r0.mean(0)) & (c > 0)),
            "no-gate": _standardised(c, np.ones(c.shape, bool)),
            "centred": _standardised(c2, (d[:, :, 0] > 1) & (c2 > 0))}


def rules(ratios):
    return {name: _rank_p(t) for name, t in scores(ratios).items()}
