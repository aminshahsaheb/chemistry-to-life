"""Round 36: GPT's conditional sampler against the repository, part by part. Synthetic rows only.

    python3 -I gpt_checks.py REPOSITORY W {selection | statistic | kernel}

His program is loaded from rounds/raw/round35_gpt_files/ and its functions are called as they are.

selection: row_selection_cached() against classify() of the repository and the compiled rule, on random rows, rows with a
           shifted segment (the pattern of a compensating deletion and insertion) and rows that write a second primer
           site into the window.
statistic: frame_scan_C() against frame_scan() of the repository.
kernel:    on small cases, every matrix with the given margins whose rows pass the rule is listed, and his
           attempt_symmetric_swap() is run for every ordered pair of cells (a generator that returns the chosen pair
           replaces the random one). This gives his transition matrix exactly: is it symmetric, does it stay inside the
           list, is the list connected? The compiled chain is then run from the same start.
"""
import ctypes
import importlib.util
import itertools
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402

repo, work, mode = Path(sys.argv[1]).resolve(), sys.argv[2], sys.argv[3]
engine = K.Engine(repo, work)
spec = importlib.util.spec_from_file_location(
    "gpt_sampler", repo / "rounds/raw/round35_gpt_files/round36_independent_conditional_sampler.py")
G = importlib.util.module_from_spec(spec)
spec.loader.exec_module(G)
rng = np.random.default_rng(K.seed_of("gpt", mode))
BITS = np.arange(45, dtype=np.uint64)


def matrix_of(mask, letters):
    """His format: -1 = match, 0..3 = product base."""
    hit = ((mask[:, None] >> BITS) & 1).astype(bool)
    return np.where(hit, letters.astype(np.int8), -1).astype(np.int8)


def mask_of(matrix):
    hit = matrix >= 0
    return (np.ascontiguousarray((hit.astype(np.uint64) << BITS).sum(1, dtype=np.uint64)),
            np.ascontiguousarray(np.where(hit, matrix, 0).astype(np.uint8)))


def selection():
    for strand in ("minus", "plus"):
        assert G.REFERENCES[strand] == engine.S.CORRECT[strand], "references differ"
    assert G.LEFT == engine.S.LEFT and G.RIGHT == engine.S.RIGHT
    total, refused, differ_repo, differ_compiled, primer = 0, [0, 0], [0, 0], [0, 0], 0
    differ_old, old_without_repeat = [0, 0], [0, 0]
    for strand in ("minus", "plus"):
        ref = engine.geometry[strand][0]
        for q in (0.04, 0.12, 0.3):
            hit = rng.random((4000, 45)) < q
            matrix = np.where(hit, (ref[13:58] + rng.integers(1, 4, (4000, 45))) % 4, -1).astype(np.int8)
            for r in range(0, 4000, 2):                  # a segment copied from one letter away, either direction
                a, b = sorted(int(x) for x in rng.choice(45, 2, replace=False))
                step = 1 if rng.random() < 0.5 else -1
                for j in range(a, b + 1):
                    letter = ref[13 + j + step]
                    matrix[r, j] = letter if letter != ref[13 + j] else -1
            for r in range(1, 401, 2):                   # a second copy of a primer site inside the window
                site = engine.S.rc_dna(engine.S.LEFT if rng.random() < 0.5 else engine.S.RIGHT)
                start = int(rng.integers(0, 45 - len(site) + 1))
                for i, c in enumerate(site):
                    j = start + i
                    matrix[r, j] = "ACGT".index(c) if "ACGT".index(c) != ref[13 + j] else -1
            mask, letters = mask_of(matrix)
            compiled = [engine.select(strand, mask, letters, u) for u in (0, 1)]
            old = [np.zeros(4000, np.uint8), np.zeros(4000, np.uint8)]
            for u in (0, 1):                                 # the round-35 rule, without the primer condition
                engine.so.select_rows(ctypes.c_int(4000), K.ptr(mask), K.ptr(letters), K.ptr(ref), ctypes.c_int(u),
                                      K.ptr(old[u]))
            for r in range(4000):
                his = G.row_selection_cached(strand, tuple(int(x) for x in matrix[r]))
                span = "".join(G.BASES[int(c)] for c in ref)
                span = span[:13] + "".join(G.BASES[int(c)] if c >= 0 else span[13 + j] for j, c in enumerate(matrix[r])) + span[58:]
                cls = engine.S.classify(engine.S.rc_dna(span), strand)
                mine = (cls.s0_anchor == "in", cls.s0_model == "in")
                total += 1
                primer += cls.repeat
                for s in (0, 1):
                    refused[s] += not mine[s]
                    differ_repo[s] += bool(his[s]) != mine[s]
                    differ_compiled[s] += bool(compiled[s][r]) != mine[s]
                    differ_old[s] += bool(old[s][r]) != mine[s]
                    old_without_repeat[s] += bool(old[s][r]) != mine[s] and not cls.repeat
    print(f"references and primer sites equal; {total} rows")
    print(f"refused by classify(): S0-anchor {refused[0]}, S0-model {refused[1]}; repeated primer site in {primer}")
    print(f"his rule against classify(): S0-anchor {differ_repo[0]} different, S0-model {differ_repo[1]} different")
    print(f"compiled rule of round 36 (with the primer condition) against classify(): {differ_compiled[0]} and "
          f"{differ_compiled[1]} different")
    print(f"compiled rule of round 35 (without it): {differ_old[0]} and {differ_old[1]} different, of which in rows "
          f"without a repeated site {old_without_repeat[0]} and {old_without_repeat[1]}")


def statistic():
    largest, count = 0.0, 0
    for strand in ("minus", "plus"):
        for i in range(150):
            n = int(rng.integers(50, 1500))
            mask, letters = engine.reads(strand, rng, n, rate=float(rng.uniform(0.01, 0.2)), profile=0.9,
                                         quality=0.5, planted=0.05 * (i % 2))
            matrix = matrix_of(mask, letters)
            his = G.frame_scan_C(strand, matrix)
            X = matrix >= 0
            if strand == "plus":
                scan = engine.W.frame_scan(engine.W.plus_matrix(X)[0], segments=engine.W.PLUS39_SEGMENTS)
            else:
                scan = engine.W.frame_scan(X)
            repo_r = [scan[s]["ratio"] for s in (0, 1, 2)]
            compiled = engine.ratios(strand, mask)
            for s, name in enumerate(("R0", "R1", "R2")):
                largest = max(largest, abs(his[name] - repo_r[s]), abs(compiled[s] - repo_r[s]))
            largest = max(largest, abs(his["C"] - (repo_r[0] - max(repo_r[1:]))))
            count += 1
    print(f"R0, R1, R2, C on {count} matrices: largest difference between his program, the compiled code and "
          f"frame_scan() {largest:.1e}")


class Pair:
    """Stands for the random generator: choice() returns the pair it was given."""

    def __init__(self, i, j):
        self.pair = np.array([i, j])

    def choice(self, m, size, replace):
        assert size == 2 and not replace and self.pair.max() < m
        return self.pair


def small_case():
    """A strand, a universe of (window column, product letter) pairs chosen so that the rule can refuse combinations,
    and a starting matrix of 3 or 4 rows with 2 to 4 substitutions that passes it."""
    while True:
        strand = "minus" if rng.random() < 0.5 else "plus"
        ref = engine.geometry[strand][0]
        a, step = int(rng.integers(0, 41)), 1 if rng.random() < 0.5 else -1
        universe = [(j, int(ref[13 + j + step])) for j in range(a, a + 4) if ref[13 + j + step] != ref[13 + j]]
        others = [j for j in range(45) if not a <= j < a + 4]
        for j in rng.choice(others, 2, replace=False):
            universe.append((int(j), int((ref[13 + j] + rng.integers(1, 4)) % 4)))
        if universe and rng.random() < 0.6:              # a second letter in one column
            j, letter = universe[int(rng.integers(len(universe)))]
            second = [c for c in range(4) if c not in (letter, int(ref[13 + j]))]
            universe.append((j, int(rng.choice(second))))
        columns = sorted({j for j, _ in universe})
        rows = []
        for _ in range(int(rng.integers(3, 5))):
            k = int(rng.integers(2, min(4, len(columns)) + 1))
            row = np.full(45, -1, np.int8)
            for j in rng.choice(columns, k, replace=False):
                row[j] = int(rng.choice([c for jj, c in universe if jj == j]))
            rows.append(row)
        matrix = np.array(rows)
        if all(G.row_selection_cached(strand, tuple(int(x) for x in row))[0] for row in matrix):
            return strand, universe, matrix


def listed(strand, universe, matrix):
    """Every matrix with the margins of `matrix` whose rows use the universe: (all of them, those the rule keeps)."""
    k = (matrix >= 0).sum(1)
    want = {(j, c): int((matrix[:, j] == c).sum()) for j, c in universe}
    options, passes = [], []
    for size in k:
        rows = [combo for combo in itertools.combinations(universe, int(size)) if len({j for j, _ in combo}) == size]
        options.append(rows)
    every, kept = [], []

    def extend(i, left, chosen):
        if i == len(k):
            if not any(left.values()):
                state = np.full((len(k), 45), -1, np.int8)
                for r, combo in enumerate(chosen):
                    for j, c in combo:
                        state[r, j] = c
                every.append(state)
                if all(G.row_selection_cached(strand, tuple(int(x) for x in row))[0] for row in state):
                    kept.append(state)
            return
        for combo in options[i]:
            if all(left[cell] > 0 for cell in combo):
                for cell in combo:
                    left[cell] -= 1
                extend(i + 1, left, chosen + [combo])
                for cell in combo:
                    left[cell] += 1

    extend(0, want, [])
    return every, kept


def compiled_visits(strand, matrix, samples=20000, steps=10):
    ref = engine.geometry[strand][0]
    mask, letters = mask_of(matrix)
    owner, pos = np.nonzero(matrix >= 0)
    owner, pos = np.ascontiguousarray(owner, np.int32), np.ascontiguousarray(pos, np.uint8)
    engine.set_sites(strand)
    chain = engine.so.swap_full
    seed, seen = ctypes.c_uint64(int(rng.integers(2 ** 62))), {}
    for _ in range(samples):
        chain(steps, len(owner), K.ptr(owner), K.ptr(pos), K.ptr(mask), K.ptr(letters), K.ptr(ref), 0, ctypes.byref(seed))
        key = matrix_of(mask, letters).tobytes()
        seen[key] = seen.get(key, 0) + 1
    return seen


def kernel(cases=600):
    binding = trivial = asymmetric = outside = stale = disconnected = 0
    states_total = proposals = compared = same_set = 0
    low, high, unreached = 9.0, 0.0, []
    for _ in range(cases):
        strand, universe, matrix = small_case()
        every, kept = listed(strand, universe, matrix)
        binding += len(kept) < len(every)
        trivial += len(kept) < 2
        index = {s.tobytes(): i for i, s in enumerate(kept)}
        counts = np.zeros((len(kept), len(kept)), np.int64)
        for x, state in enumerate(kept):
            cells = G.error_cells(state)
            for i, j in itertools.permutations(range(len(cells)), 2):
                new, book = state.copy(), list(cells)
                G.attempt_symmetric_swap(new, book, strand, Pair(i, j))
                proposals += 1
                y = index.get(new.tobytes())
                if y is None:
                    outside += 1
                    continue
                stale += sorted(book) != G.error_cells(new)
                counts[x, y] += 1
        states_total += len(kept)
        asymmetric += int((counts != counts.T).any())
        component, frontier = {index[matrix.tobytes()]}, [index[matrix.tobytes()]]
        while frontier:
            x = frontier.pop()
            for y in np.flatnonzero(counts[x]):
                if int(y) not in component:
                    component.add(int(y))
                    frontier.append(int(y))
        if len(component) < len(kept):
            disconnected += 1
            unreached.append((len(kept) - len(component)) / len(kept))
        if 2 <= len(component) <= 60:
            seen = compiled_visits(strand, matrix)
            compared += 1
            same = set(seen) == {kept[i].tobytes() for i in component}
            same_set += same
            if same:
                share = np.array(list(seen.values())) / sum(seen.values()) * len(component)
                low, high = min(low, share.min()), max(high, share.max())
    print(f"{cases} cases, {states_total} admissible matrices, {proposals} proposals of his kernel")
    print(f"the rule refuses at least one matrix with the right margins in {binding} cases; "
          f"{trivial} cases have one admissible matrix only")
    print(f"transition counts not symmetric: {asymmetric} cases; moves leaving the admissible list: {outside}; "
          f"cell list out of date after a move: {stale}")
    print(f"admissible matrices not connected by his moves: {disconnected} cases"
          + (f", up to {max(unreached):.0%} of the list out of reach of the start" if unreached else ""))
    print(f"compiled chain from the same start: visits exactly the component of his kernel in {same_set} "
          f"of {compared} cases; share of visits times component size between {low:.2f} and {high:.2f}")


{"selection": selection, "statistic": statistic, "kernel": kernel}[mode]()
