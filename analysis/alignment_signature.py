"""Reference implementation of 'all optimal alignments' and of the S2 alignment signature (PREREG v0.7).

Purpose. PREREG section 3 says a read enters the S2 matrix only if all its optimal alignments agree.
In a homopolymer (reference AAAA, read AAAAA) one insertion has several optimal alignments that differ
only in WHERE the inserted A sits, so the raw signatures are never identical and every such read would be
thrown away. Round 23 (GPT, C-130) proposed canonical left-normalisation: move each gap as far left as it
goes while the aligned strings stay the same. This module is the slow, exhaustive reference for that
idea and for the version that survived testing (C-131). It is a specification and a test oracle, not the
pipeline.

Result of the exhaustive tests (tests/test_numbers.py, binary and ternary alphabets): moving gap blocks
left one by one is NOT a canonical form. Reference AAAA, read AAAAAC has five optimal alignments that are
one equivalence class (the inserted A sits at any of the five places of the run, the C after the run), yet
left-first shifting stops at two different alignments, I====I and ====II (the block AC cannot move left
because its last base differs from the base it would pass). So `left_normalise` is kept only as the
documented counter-example. The rule that works is on the CLASS: two optimal alignments are equivalent
when one can be turned into the other by moving gap blocks one column at a time along identical
sequence; a read is usable when ALL its optimal alignments form ONE class; the class is reported by its
lexicographically smallest member (gaps as far left as possible, order I < D < X < =).

Conventions (unit cost for mismatch, insertion and deletion, as in PREREG section 3):
  ops string over '=' (match), 'X' (mismatch), 'I' (read base not in the reference), 'D' (reference base
  not in the read). '=' and 'X' consume one reference and one read base, 'I' one read base, 'D' one
  reference base.
  event list ('X', i, read_base) / ('D', i, ref_bases) / ('I', i, read_bases): i is the number of
  reference bases consumed before the event; consecutive gap columns of one kind form one block.

Normalisation step: a gap block that is directly preceded by a match column moves one column to the left
when the last base of the block equals the base of that match column (reference base for D, read base for
I). The aligned strings and the cost do not change. A block preceded by a mismatch or by another kind of
column does not move: shifting past a mismatch gives a different alignment (different read base against
the mismatch), which is a real ambiguity and stays one.

What the normal form is NOT: it is a standard representation of a set of equivalent alignments, not the
place where the molecular event happened (GPT, round 23).
"""
from __future__ import annotations

import random
from functools import lru_cache

WINDOW = (13, 58)  # reference indices of the 45 window positions: 13 <= i < 58 on the 74-nt references


def optimum(ref: str, read: str):
    """(cost, number of optimal alignments) by dynamic programming; the exact count, never cut off."""
    n, m = len(ref), len(read)
    cost = [[0] * (m + 1) for _ in range(n + 1)]
    cnt = [[1] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        cost[i][0], cnt[i][0] = i, 1
    for j in range(m + 1):
        cost[0][j], cnt[0][j] = j, 1
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            opts = ((cost[i - 1][j - 1] + (ref[i - 1] != read[j - 1]), cnt[i - 1][j - 1]),
                    (cost[i - 1][j] + 1, cnt[i - 1][j]), (cost[i][j - 1] + 1, cnt[i][j - 1]))
            best = min(o[0] for o in opts)
            cost[i][j] = best
            cnt[i][j] = sum(o[1] for o in opts if o[0] == best)
    return cost[n][m], cnt[n][m]


def optimal_alignments(ref: str, read: str, limit: int | None = None):
    """All optimal alignments as ops strings, or None when there are more than `limit` of them."""
    n, m = len(ref), len(read)
    c, k = optimum(ref, read)
    if limit is not None and k > limit:
        return None
    dist = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for j in range(m + 1):
            if i == 0 or j == 0:
                dist[i][j] = i + j
            else:
                dist[i][j] = min(dist[i - 1][j - 1] + (ref[i - 1] != read[j - 1]), dist[i - 1][j] + 1,
                                 dist[i][j - 1] + 1)
    out: list[str] = []

    def back(i, j, acc):
        if i == 0 and j == 0:
            out.append("".join(reversed(acc)))
            return
        if i > 0 and j > 0:
            d = dist[i - 1][j - 1] + (ref[i - 1] != read[j - 1])
            if d == dist[i][j]:
                back(i - 1, j - 1, acc + ["=" if ref[i - 1] == read[j - 1] else "X"])
        if i > 0 and dist[i - 1][j] + 1 == dist[i][j]:
            back(i - 1, j, acc + ["D"])
        if j > 0 and dist[i][j - 1] + 1 == dist[i][j]:
            back(i, j - 1, acc + ["I"])

    back(n, m, [])
    assert len(out) == k and all(cost_of(o) == c for o in out)
    return out


def cost_of(ops: str) -> int:
    return sum(ch != "=" for ch in ops)


def replay(ref: str, read: str, ops: str) -> bool:
    """True when the ops string is a valid alignment of exactly these two strings."""
    i = j = 0
    for ch in ops:
        if ch in "=X":
            if i >= len(ref) or j >= len(read) or (ref[i] == read[j]) != (ch == "="):
                return False
            i += 1
            j += 1
        elif ch == "D":
            i += 1
        elif ch == "I":
            j += 1
        else:
            return False
    return i == len(ref) and j == len(read)


def events(ref: str, read: str, ops: str):
    """Raw signature: the ordered event list of an alignment (see the module docstring)."""
    ev, i, j, p = [], 0, 0, 0
    while p < len(ops):
        ch = ops[p]
        if ch == "=":
            i += 1
            j += 1
            p += 1
        elif ch == "X":
            ev.append(("X", i, read[j]))
            i += 1
            j += 1
            p += 1
        else:
            q = p
            while q < len(ops) and ops[q] == ch:
                q += 1
            n = q - p
            if ch == "D":
                ev.append(("D", i, ref[i:i + n]))
                i += n
            else:
                ev.append(("I", i, read[j:j + n]))
                j += n
            p = q
    return tuple(ev)


def _runs(ops: str):
    """(start, end, kind) of every gap block."""
    out, p = [], 0
    while p < len(ops):
        if ops[p] in "ID":
            q = p
            while q < len(ops) and ops[q] == ops[p]:
                q += 1
            out.append((p, q, ops[p]))
            p = q
        else:
            p += 1
    return out


def _consumed(ops: str, upto: int):
    """(reference bases, read bases) consumed by ops[:upto]."""
    seg = ops[:upto]
    return sum(c in "=XD" for c in seg), sum(c in "=XI" for c in seg)


def _shift(ref: str, read: str, ops: str, run, direction: int):
    """Move one gap block one column left (-1) or right (+1) if that keeps the aligned strings; else None."""
    s, e, kind = run
    L = e - s
    a, c = _consumed(ops, s)  # reference / read position where the block starts
    if direction < 0:
        if s == 0 or ops[s - 1] != "=":
            return None
        match_base = ref[a - 1] if kind == "D" else read[c - 1]
        last = ref[a + L - 1] if kind == "D" else read[c + L - 1]
        if match_base != last:
            return None
        return ops[:s - 1] + ops[s:e] + "=" + ops[e:]
    if e >= len(ops) or ops[e] != "=":
        return None
    match_base = ref[a + L] if kind == "D" else read[c + L]
    first = ref[a] if kind == "D" else read[c]
    if match_base != first:
        return None
    return ops[:s] + "=" + ops[s:e] + ops[e + 1:]


def left_normalise(ref: str, read: str, ops: str, order: str = "left", rng: random.Random | None = None) -> str:
    """Shift gap blocks left, one column at a time, until none can move. `order` only decides which movable
    block goes first ('left', 'right' or 'random'); the tests show the result does not depend on it."""
    while True:
        movable = [r for r in _runs(ops) if _shift(ref, read, ops, r, -1) is not None]
        if not movable:
            return ops
        if order == "left":
            r = movable[0]
        elif order == "right":
            r = movable[-1]
        else:
            r = (rng or random).choice(movable)
        ops = _shift(ref, read, ops, r, -1)


def neighbours(ref: str, read: str, ops: str):
    """Alignments one single-column block shift away (to the left or to the right)."""
    out = []
    for r in _runs(ops):
        for d in (-1, 1):
            nxt = _shift(ref, read, ops, r, d)
            if nxt is not None:
                out.append(nxt)
    return out


def shift_classes(ref: str, read: str, alns, merge: bool = True):
    """Partition optimal alignments into gap-shift connectivity classes (short: shift classes): the connected
    components of the UNDIRECTED graph whose edges are single-column shifts of a gap block. The graph must be
    treated as undirected: a shift can merge two blocks (D=D= to =DD=) but no single shift splits one, so
    searching only forward from one alignment misses members (found in the first version of this module).
    A class can therefore hold alignments with different numbers of gap blocks (reference AA, read AAAA:
    =I=I and ==II are one class; GPT round 25, ledger C-148).
    merge=False is the sensitivity definition asked for by GPT in round 25: a shift that merges two gap blocks
    into one is not accepted, so only block-preserving (reversible) shifts connect alignments.
    Returns a list of frozensets."""
    alns = list(alns)
    parent = {o: o for o in alns}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for o in alns:
        for n in neighbours(ref, read, o):
            assert n in parent, "a shift left the set of optimal alignments"
            if not merge and len(_runs(n)) < len(_runs(o)):
                continue
            parent[find(o)] = find(n)
    groups: dict[str, set] = {}
    for o in alns:
        groups.setdefault(find(o), set()).add(o)
    return [frozenset(g) for g in groups.values()]


def blocks_and_events(ref: str, read: str, ops: str):
    """(number of gap blocks, number of events) of one alignment; the pipeline report keeps both for the
    representative of every class (GPT round 25, C-148)."""
    return len(_runs(ops)), len(events(ref, read, ops))


def window_events(ev, window=WINDOW, ins=None):
    """Events that touch the analysis window: X at reference index in [lo, hi); D when the deleted bases
    [i, i + len) intersect [lo, hi), that is i < hi and i + len > lo (PREREG v0.10, GPT round 27; before that only
    the start index i was tested); I at place in ins = (first, last), inclusive, default (lo, hi): an insertion at
    either end of the window is counted (PREREG v0.7). GPT round 24 asked for the ends to be reported apart:
    ins=(lo + 1, hi - 1) is internal only, (lo, hi - 1) adds the start end, (lo + 1, hi) the stop end."""
    lo, hi = window
    a, b = ins if ins else (lo, hi)
    out = []
    for e in ev:
        kind, i, bases = e
        if kind == "X":
            keep = lo <= i < hi
        elif kind == "D":
            keep = i < hi and i + len(bases) > lo
        else:
            keep = a <= i <= b
        if keep:
            out.append(e)
    return tuple(out)


def window_weight(ev, window=WINDOW):
    """Number of edited units inside the window: 1 per mismatch at a window position, 1 per deleted reference base
    inside [lo, hi), 1 per inserted base at a place from lo to hi. Moving a gap block inside the window, or merging
    two blocks inside it, does not change this number; only a move across a window end does."""
    lo, hi = window
    w = 0
    for kind, i, bases in ev:
        if kind == "X":
            w += lo <= i < hi
        elif kind == "D":
            w += max(0, min(i + len(bases), hi) - max(i, lo))
        elif lo <= i <= hi:
            w += len(bases)
    return w


def window_boundary(ref: str, read: str, window=WINDOW, limit: int = 64):
    """Window membership over ALL optimal alignments, not only the class representatives (GPT round 27). Returns
    None on overflow, else a dict: n_window_lists (distinct window-event lists), events_min / events_max (number of
    window events in one alignment), w_min / w_max (window_weight), touch_any / touch_all (at least one / every
    alignment has a window event), boundary_sensitive (some shift class holds alignments with different
    window_weight, so whether an edit is inside the window depends on the alignment chosen within the class)."""
    _, n_opt = optimum(ref, read)
    if n_opt > limit:
        return None
    alns = optimal_alignments(ref, read)
    per = {o: events(ref, read, o) for o in alns}
    inside = [window_events(per[o], window) for o in alns]
    weights = {o: window_weight(per[o], window) for o in alns}
    return dict(
        n_window_lists=len(set(inside)),
        events_min=min(map(len, inside)), events_max=max(map(len, inside)),
        w_min=min(weights.values()), w_max=max(weights.values()),
        touch_any=any(inside), touch_all=all(inside),
        boundary_sensitive=any(len({weights[o] for o in c}) > 1 for c in shift_classes(ref, read, alns)))


def c132_reads(n_two: int = 2000, seed: int = 7):
    """The synthetic reads of ledger C-132: for each reference of TA.CORRECT every single-base edit and n_two reads with
    two uniformly random edits, drawn from ONE generator across the two references (minus first). Yields
    (name, reference, [(read, kind)]). All tallies use this function: until round 28 boundary_tally made its own
    generator for each reference, so its plus reads with two edits were not those of C-132 (ledger X-60)."""
    from analysis.track_a_authors_filter import CORRECT
    rng, B = random.Random(seed), "ACGT"

    def rand_edit(r):
        k, i = rng.choice(("sub", "ins", "del")), rng.randrange(len(r))
        if k == "sub":
            return r[:i] + rng.choice([b for b in B if b != r[i]]) + r[i + 1:]
        return r[:i] + rng.choice(B) + r[i:] if k == "ins" else r[:i] + r[i + 1:]

    for name, ref in CORRECT.items():
        edits = ([(ref[:i] + b + ref[i + 1:], "substitution") for i in range(len(ref)) for b in B if b != ref[i]]
                 + [(ref[:i] + b + ref[i:], "insertion") for i in range(len(ref) + 1) for b in B]
                 + [(ref[:i] + ref[i + 1:], "deletion") for i in range(len(ref))])
        edits += [(rand_edit(rand_edit(ref)), "two random edits") for _ in range(n_two)]
        yield name, ref, edits


def window_deletions(ref: str, read: str, window=WINDOW, limit: int = 64):
    """The two S2 bounds of PREREG v0.11 (GPT round 28): the window positions (0 is reference index lo) deleted in at
    least one optimal alignment and in every one. A deletion can stay inside the window in every alignment and still
    sit in another column, which the boundary report does not show. Returns (any, all) as frozensets, None on overflow."""
    if optimum(ref, read)[1] > limit:
        return None
    lo, hi = window
    sets = [frozenset(q - lo for kind, i, bases in events(ref, read, o) if kind == "D"
                      for q in range(i, i + len(bases)) if lo <= q < hi)
            for o in optimal_alignments(ref, read)]
    return frozenset().union(*sets), sets[0].intersection(*sets[1:])


BOUNDARY_COLUMNS = ("n_window_lists", "events_min", "events_max", "w_min", "w_max", "touch_any", "touch_all",
                    "boundary_sensitive")


def run_boundary(vectors, window=WINDOW, limit: int = 64):
    """Tab-separated report of window_boundary, one line per vector (ALIGNMENT_SPEC.md section 9); true and false
    are written as 1 and 0; all eight columns are empty on overflow."""
    lines = ["id\toverflow\t" + "\t".join(BOUNDARY_COLUMNS)]
    for vid, ref, read in vectors:
        r = window_boundary(ref, read, window=window, limit=limit)
        if r is None:
            lines.append(f"{vid}\t1" + "\t" * len(BOUNDARY_COLUMNS))
        else:
            lines.append(f"{vid}\t0\t" + "\t".join(str(int(r[k])) for k in BOUNDARY_COLUMNS))
    return "\n".join(lines) + "\n"


_ORDER = {"I": 0, "D": 1, "X": 2, "=": 3}


def representative(cls):
    """Lexicographically smallest member of a shift class: gaps as far left as possible."""
    return min(cls, key=lambda o: [_ORDER[c] for c in o])


def classify(ref: str, read: str, window=None, limit: int = 64):
    """Summary of one read for the S2 rule (PREREG v0.7). Returns a dict with
    n_opt (exact count), overflow (more than `limit`), n_raw (distinct raw signatures: the v0.6 rule),
    n_leftfirst (distinct left-first normal forms: GPT's proposal, kept for comparison, not canonical),
    n_class (number of shift classes: the v0.7 rule) and, when `window` is given, n_class_window (distinct
    window events among the class representatives, insertion places 13 to 58) and the three variants of the
    insertion range (internal 14 to 57, with the start end 13 to 57, with the stop end 14 to 58).
    usable_raw / usable_class are the two rules. Round 25 adds n_class_nomerge / usable_nomerge (no merge move,
    shift_classes(merge=False)) and the two sensitivities n_class_window_start_only (insertions only at place 13)
    and n_class_window_end_only (insertions only at place 58); X and D follow the main window rule. The nine
    columns of run_vectors are unchanged."""
    cost, n_opt = optimum(ref, read)
    if n_opt > limit:
        return dict(cost=cost, n_opt=n_opt, overflow=True, n_raw=None, n_leftfirst=None, n_class=None,
                    n_class_window=None, n_class_window_internal=None, n_class_window_start=None,
                    n_class_window_end=None, n_class_window_start_only=None, n_class_window_end_only=None,
                    n_class_nomerge=None, usable_raw=False, usable_class=False, usable_nomerge=False)
    alns = optimal_alignments(ref, read)
    raw = {events(ref, read, o) for o in alns}
    lf = {events(ref, read, left_normalise(ref, read, o)) for o in alns}
    classes = shift_classes(ref, read, alns)
    out = dict(cost=cost, n_opt=n_opt, overflow=False, n_raw=len(raw), n_leftfirst=len(lf),
               n_class=len(classes), n_class_window=None, n_class_window_internal=None,
               n_class_window_start=None, n_class_window_end=None, n_class_window_start_only=None,
               n_class_window_end_only=None, usable_raw=len(raw) == 1, usable_class=len(classes) == 1)
    nm = shift_classes(ref, read, alns, merge=False)
    out["n_class_nomerge"], out["usable_nomerge"] = len(nm), len(nm) == 1
    if window:
        lo, hi = window
        reps = [events(ref, read, representative(c)) for c in classes]
        for key, ins in (("n_class_window", (lo, hi)), ("n_class_window_internal", (lo + 1, hi - 1)),
                         ("n_class_window_start", (lo, hi - 1)), ("n_class_window_end", (lo + 1, hi)),
                         ("n_class_window_start_only", (lo, lo)), ("n_class_window_end_only", (hi, hi))):
            out[key] = len({window_events(ev, window, ins) for ev in reps})
    return out


# ---- test vectors for an independent implementation (PREREG v0.7, freeze precondition 5) ----
def build_vectors(seed: int = 20261219):
    """Reference/read pairs for the independent aligner. Ids are stable; the list is fixed by the seed."""
    from analysis.track_a_authors_filter import CORRECT
    rng = random.Random(seed)
    B = "ACGT"
    out = []

    def add(tag, ref, read):
        out.append((f"{tag}-{len(out):03d}", ref, read))

    for ref, read in (("AAAA", "AAAAA"), ("AAAA", "AAA"), ("AAAA", "AA"), ("AAAA", "AAAAAC"), ("AAAA", "AAACAA"),
                      ("ACAC", "ACACAC"), ("ACAC", "AC"), ("AACA", "AAACCA"), ("AGGGT", "AGGT"), ("ACGT", "AGT"),
                      ("AC", "CA"), ("ACGT", "ACGT"), ("AAAAAAAAAA", "AAAAA"), ("ACGTACGT", "ACGTTACGT"),
                      ("CCCCCC", "CCCCCCC"), ("GATTACA", "GATACA"), ("AAAT", "AAT"), ("TAAA", "TAA")):
        add("hand", ref, read)
    for name, ref in sorted(CORRECT.items()):
        for pos in (0, 1, 12, 13, 14, 30, 56, 57, 58, 59, 72, 73):  # window ends and reference ends
            add(f"{name}-del", ref, ref[:pos] + ref[pos + 1:])
            add(f"{name}-ins", ref, ref[:pos] + rng.choice(B) + ref[pos:])
        add(f"{name}-ins-end", ref, ref + rng.choice(B))
        for _ in range(20):
            read = ref
            for _ in range(2):
                k, i = rng.choice(("sub", "ins", "del")), rng.randrange(len(read))
                read = (read[:i] + rng.choice([b for b in B if b != read[i]]) + read[i + 1:] if k == "sub" else
                        read[:i] + rng.choice(B) + read[i:] if k == "ins" else read[:i] + read[i + 1:])
            add(f"{name}-two", ref, read)
        for _ in range(10):
            read = ref
            for _ in range(3):
                k, i = rng.choice(("sub", "ins", "del")), rng.randrange(len(read))
                read = (read[:i] + rng.choice([b for b in B if b != read[i]]) + read[i + 1:] if k == "sub" else
                        read[:i] + rng.choice(B) + read[i:] if k == "ins" else read[:i] + read[i + 1:])
            add(f"{name}-three", ref, read)
    for _ in range(40):
        L = rng.randint(4, 9)
        ref = "".join(rng.choice("AC") for _ in range(L))
        read = "".join(rng.choice("AC") for _ in range(max(1, L + rng.randint(-2, 2))))
        add("short", ref, read)
    # round 24 (GPT): exact boundary of the 64-optima limit, repeats, adjacent events, window ends
    for ref, read in (("AAACCCCA", "CCCCAAACC"),   # exactly 64 optimal alignments (usable by count)
                      ("AAAAACCC", "ACACCAAA"),    # exactly 65 (overflow by one)
                      ("AAATAAA", "AAAATAA"), ("ACACACAC", "ACACACACAC"), ("ACACACAC", "ACACAC"),
                      ("ACGACGACG", "ACGACGACGACGACG"), ("ACGTACGT", "ACGGTACGGT"), ("GATGATGAT", "GATGATGATGAT"),
                      ("ACGTACGT", "ACTGTACGT"), ("AA", "ACC"), ("ACGT", "ACCGT"), ("ACGTT", "AGGTT"),
                      ("AAAAAA", "AAA"), ("ACACAC", "AC"), ("AAAT", "AAAAT"), ("GAAAC", "GAAAAAC"),
                      ("AACCAACC", "AACCCAACC"), ("AACC", "ACCC")):
        add("r25", ref, read)
    # reads whose class count changes with the insertion range of the window (found by search, fixed here as literals)
    for name, read in (("minus", "GGGCTGCCAACCCAGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCGGGTCGGCATGGCATC"),
                       ("minus", "GGGCTGCCAACCGGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCAAGGTCGGCATGGCATC"),
                       ("plus", "GGGCTGCCAACCCAGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCGGGTCGGCATGGCATC"),
                       ("plus", "GGGCTGCCAACCGGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCAAGGTCGGCATGGCATC")):
        add(f"r25-{name}-windowends", CORRECT[name], read)
    for name, ref in sorted(CORRECT.items()):
        for pos in (13, 58):  # insertion exactly at a window end: equal to the left base, equal to the right base, neither
            left, right = ref[pos - 1], ref[pos]
            for b in dict.fromkeys((left, right, next(x for x in B if x not in (left, right)))):
                add(f"r25-{name}-ins{pos}", ref, ref[:pos] + b + ref[pos:])
    return out


def run_vectors(vectors, window=WINDOW, limit: int = 64):
    """Tab-separated report, one line per vector. Columns: id, n_opt (exact), overflow (0/1), n_class,
    n_class_window, n_class_window_internal, n_class_window_start, n_class_window_end (see classify), then
    the representative alignment of every class (lexicographically smallest member; classes sorted), joined
    by '|'; the last five columns are empty on overflow."""
    lines = ["id\tn_opt\toverflow\tn_class\tn_class_window\tn_class_window_internal\tn_class_window_start\tn_class_window_end\trepresentatives"]
    for vid, ref, read in vectors:
        c = classify(ref, read, window=window, limit=limit)
        if c["overflow"]:
            lines.append(f"{vid}\t{c['n_opt']}\t1\t\t\t\t\t\t")
            continue
        reps = sorted(representative(k) for k in shift_classes(ref, read, optimal_alignments(ref, read)))
        lines.append(f"{vid}\t{c['n_opt']}\t0\t{c['n_class']}\t{c['n_class_window']}\t{c['n_class_window_internal']}\t"
                     f"{c['n_class_window_start']}\t{c['n_class_window_end']}\t" + "|".join(reps))
    return "\n".join(lines) + "\n"


def read_vectors(path):
    """Read an input file under the input contract of ALIGNMENT_SPEC.md section 1: UTF-8 text without a byte-order
    mark, tab separated, first line exactly 'id<TAB>reference<TAB>read', then one line per read with exactly three
    non-empty fields, reference and read only the letters A, C, G, T, identifiers unique as exact strings (no
    trimming, no case folding, no Unicode normalisation). Any violation stops with ValueError naming the line;
    nothing is skipped silently. A final line without a newline is accepted; an empty line is not."""
    import re
    with open(path, "rb") as fh:
        data = fh.read()
    if data.startswith(b"\xef\xbb\xbf"):
        raise ValueError("line 1: a UTF-8 byte-order mark is not allowed")
    raw = data.split(b"\n")
    if raw and raw[-1] == b"":
        raw.pop()
    lines = []
    for n, chunk in enumerate(raw, start=1):
        try:
            lines.append(chunk.decode("utf-8"))
        except UnicodeDecodeError:
            raise ValueError(f"line {n}: not valid UTF-8") from None
    if not lines or lines[0] != "id\treference\tread":
        raise ValueError("line 1: the header must be exactly id<TAB>reference<TAB>read")
    seen, out = set(), []
    for n, line in enumerate(lines[1:], start=2):
        if "\r" in line:
            raise ValueError(f"line {n}: carriage return (Windows line ending) is not allowed")
        f = line.split("\t")
        if len(f) != 3 or not all(f):
            raise ValueError(f"line {n}: expected exactly three non-empty tab-separated fields, got {len(f)}"
                             + (" (empty field or empty line)" if len(f) == 3 or line == "" else ""))
        vid, ref, read = f
        if not re.fullmatch("[ACGT]+", ref) or not re.fullmatch("[ACGT]+", read):
            raise ValueError(f"line {n} ({vid}): reference and read must consist only of the letters A, C, G, T")
        if vid in seen:
            raise ValueError(f"line {n}: duplicate identifier {vid}")
        seen.add(vid)
        out.append((vid, ref, read))
    return out


def write_report(in_path, out_path, make):
    """Read in_path under the input contract and write make(vectors) to out_path. The output must not be the input
    file; it is written to a temporary file next to out_path and moved into place only after it is complete, so a
    failed run leaves an existing out_path as it was. Returns (number of reads, text)."""
    import os
    if os.path.exists(out_path) and os.path.samefile(in_path, out_path):
        raise ValueError("the output path is the input file")
    vec = read_vectors(in_path)
    text = make(vec)
    tmp = f"{out_path}.{os.getpid()}.tmp"
    try:
        with open(tmp, "x", encoding="utf-8", newline="") as fh:
            fh.write(text)
        os.replace(tmp, out_path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return len(vec), text


def sensitivity():
    """Round 25 (GPT): reads that are usable under the raw rule, the class rule and the no-merge rule, on the same
    reads as ledger C-132 (same seed and order), plus the 200 test vectors. About 20 seconds."""
    lines = ["reads usable under: raw identical alignments / class rule (merge moves allowed) / no-merge rule; "
             "last number: reads usable under the class rule only because of merge moves"]
    for name, ref, edits in c132_reads():
        rows = {}
        for read, k in edits:
            c = classify(ref, read)
            r = rows.setdefault(k, [0, 0, 0, 0, 0])
            r[0] += 1
            r[1] += c["usable_raw"]
            r[2] += c["usable_class"]
            r[3] += c["usable_nomerge"]
            r[4] += c["usable_class"] and not c["usable_nomerge"]
        lines.append(f"{name} reference [reads, raw, class, no-merge, class-only-by-merge]: {rows}")
    vec = build_vectors()
    diff = [(v, classify(r, q)) for v, r, q in vec]
    diff = [(v, c["n_class"], c["n_class_nomerge"]) for v, c in diff if not c["overflow"] and c["n_class"] != c["n_class_nomerge"]]
    lines.append(f"test vectors: {len(vec)}; vectors whose class count changes without merge moves: {len(diff)}: "
                 + ", ".join(f"{v} ({a} -> {b})" for v, a, b in diff))
    return "\n".join(lines)


def boundary_tally():
    """Round 27: how often window membership depends on the alignment chosen inside a class, on the synthetic reads of
    ledger C-132 (c132_reads). Only reads usable under the class rule (one class). About one minute."""
    lines = ["reads with one class [reads, window event in some alignments but not in all, boundary-sensitive: window "
             "weight differs between alignments]"]
    for name, ref, edits in c132_reads():
        rows = {}
        for read, k in edits:
            if not classify(ref, read)["usable_class"]:
                continue
            b = window_boundary(ref, read)
            r = rows.setdefault(k, [0, 0, 0])
            r[0] += 1
            r[1] += b["touch_any"] and not b["touch_all"]
            r[2] += b["boundary_sensitive"]
        lines.append(f"{name} reference: {rows}")
    return "\n".join(lines)


def s2_tally():
    """Round 28: what depends on the alignment chosen inside the class of a usable S2 read, on the reads of C-132
    (PREREG v0.11 section 4). About one minute."""
    lines = ["reads with one class [reads; substituted columns differ between alignments; inserted or deleted base "
             "totals differ; deletion columns of the window differ; of those, not boundary-sensitive]"]
    for name, ref, edits in c132_reads():
        rows = {}
        for read, k in edits:
            if not classify(ref, read)["usable_class"]:
                continue
            ev = [events(ref, read, o) for o in optimal_alignments(ref, read)]
            x = {tuple(e for e in v if e[0] == "X") for v in ev}
            n = {tuple(sum(len(e[2]) for e in v if e[0] == t) for t in "ID") for v in ev}
            cols = {frozenset(q for kind, i, bases in v if kind == "D" for q in range(i, i + len(bases))
                              if WINDOW[0] <= q < WINDOW[1]) for v in ev}
            r = rows.setdefault(k, [0, 0, 0, 0, 0])
            r[0] += 1
            r[1] += len(x) > 1
            r[2] += len(n) > 1
            r[3] += len(cols) > 1
            r[4] += len(cols) > 1 and not window_boundary(ref, read)["boundary_sensitive"]
        lines.append(f"{name} reference: {rows}")
    return "\n".join(lines)


def tally():
    """The counts of ledger claims C-131 (small alphabets) and C-132 (real references). About three minutes."""
    import itertools
    lines = []
    for alpha, Ls, dm in (("AC", (4, 5, 6, 7), (-2, 3)), ("ACG", (4, 5), (-1, 2))):
        t = dict(pairs=0, overflow=0, multi=0, raw=0, leftfirst=0, one_class=0, leftfirst_false_ambiguous=0)
        for L in Ls:
            for ref in map("".join, itertools.product(alpha, repeat=L)):
                for m in range(max(1, L + dm[0]), L + dm[1]):
                    for read in map("".join, itertools.product(alpha, repeat=m)):
                        c = classify(ref, read)
                        t["pairs"] += 1
                        if c["overflow"]:
                            t["overflow"] += 1
                            continue
                        t["multi"] += c["n_opt"] > 1
                        t["raw"] += c["usable_raw"]
                        t["leftfirst"] += c["n_leftfirst"] == 1
                        t["one_class"] += c["usable_class"]
                        t["leftfirst_false_ambiguous"] += c["n_class"] == 1 and c["n_leftfirst"] > 1
        lines.append(f"alphabet {alpha}, reference length {Ls[0]}-{Ls[-1]}: {t}")
    for name, ref, edits in c132_reads():
        rows = {}
        for read, k in edits:
            c = classify(ref, read, window=WINDOW)
            r = rows.setdefault(k, [0, 0, 0, 0, 0])
            r[0] += 1
            r[1] += c["usable_raw"]
            r[2] += c["n_leftfirst"] == 1
            r[3] += c["usable_class"]
            r[4] += c["n_class_window"] == 1
        lines.append(f"{name} reference [reads, usable raw, left-first, one class, one class window-only]: {rows}")
    return "\n".join(lines)


def main(argv=None):
    import argparse
    import hashlib
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tally", action="store_true", help="print the counts of claims C-131 and C-132 (about 3 minutes)")
    ap.add_argument("--sensitivity", action="store_true",
                    help="usable reads under raw / class / no-merge rules on the real references (round 25)")
    ap.add_argument("--boundary-tally", action="store_true",
                    help="how often window membership depends on the alignment inside a class (round 27)")
    ap.add_argument("--s2-tally", action="store_true",
                    help="what depends on the chosen alignment inside the class of a usable read (round 28)")
    ap.add_argument("--run", nargs=2, metavar=("IN", "OUT"),
                    help="read IN under the input contract and write the nine-column report to OUT")
    ap.add_argument("--run-boundary", nargs=2, metavar=("IN", "OUT"),
                    help="as --run, but write the window-boundary report (ALIGNMENT_SPEC.md section 9)")
    ap.add_argument("--write-vectors", metavar="DIR", help="write alignment_test_vectors.tsv (inputs only), the two "
                    "reference outputs and their sha256 files into DIR")
    a = ap.parse_args(argv)
    if a.tally:
        print(tally())
    if a.sensitivity:
        print(sensitivity())
    if a.boundary_tally:
        print(boundary_tally())
    if a.s2_tally:
        print(s2_tally())
    for paths, make in ((a.run, run_vectors), (a.run_boundary, run_boundary)):
        if paths:
            try:
                n, text = write_report(paths[0], paths[1], make)
            except ValueError as e:
                raise SystemExit(f"input error: {e}")
            print(n, "reads; output sha256", hashlib.sha256(text.encode()).hexdigest())
    if a.write_vectors:
        import pathlib
        d = pathlib.Path(a.write_vectors)
        v = build_vectors()
        files = {"alignment_test_vectors.tsv": "id\treference\tread\n" + "".join(f"{i}\t{r}\t{q}\n" for i, r, q in v),
                 "alignment_test_vectors.reference_output.tsv": run_vectors(v),
                 "alignment_test_vectors.boundary_output.tsv": run_boundary(v)}
        for name, text in files.items():
            with open(d / name, "w", encoding="utf-8", newline="") as fh:
                fh.write(text)
        for name in list(files)[1:]:
            digest = hashlib.sha256(files[name].encode()).hexdigest()
            with open(d / name.replace(".tsv", ".sha256"), "w", encoding="utf-8", newline="") as fh:
                fh.write(digest + "\n")
            print(len(v), "vectors;", name, "sha256", digest)


if __name__ == "__main__":
    main()
