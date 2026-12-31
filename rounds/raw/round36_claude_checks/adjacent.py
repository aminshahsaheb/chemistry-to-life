"""Round 36: does the frame contrast answer to errors that are merely next to each other? Synthetic only.

    python3 -I adjacent.py REPOSITORY exact               large-sample values, no sampling noise
    python3 -I adjacent.py REPOSITORY check W             a few data sets through the compiled test (W holds rule.so)
    python3 -I adjacent.py REPOSITORY repair              a candidate repair, added after the two runs above

Two mechanisms that know nothing about triplets, added to independent errors with uneven position rates:
  uniform: in a share f of reads, two further substitutions at positions j, j+1, j uniform;
  spread:  after each substitution, with probability a the next position is substituted too (a chosen so that the
           number of added adjacent pairs per read is f).
Both are compared with two further substitutions inside one triplet of the registered frame in the same share f.

Statistics:
  C': D0 - max(D1, D2), D_f = R_f / (null mean of R_f) — the contrast of the proposed rule;
  M:  adjacent and distance-2 pairs inside a triplet of frame 0 against pairs at the same distance across a triplet
      boundary: M = sum_d (O_in,d - E_in,d * O_across,d / E_across,d) / sum_d E_in,d.
O is the expected observed count of the mechanism; E is exact under the conditional null fitted to the same margins
(column sums and the law of the number of errors per read), which is what the swap chain samples from at large N.

Written before its first run. Predictions:
1. Under 'uniform' and 'spread', C' is not centred at 0: for some position profiles it is positive with D0 > 1, that is,
   in the direction of the claim.
2. M is closer to 0 than C' under both mechanisms (smaller |value| / value for the planted frame).

repair (written after 'exact' and 'check' had confirmed 1 and refuted 2 in the tails). Adjacent errors that ignore
the frame must also fall across triplet boundaries; errors inside a triplet cannot. So: B = observed / null for the
adjacent pairs across boundaries of frame 0; if B > 1, find the strength of 'uniform' and of 'spread' that gives this
B with the file's own position rates, and subtract the larger C' that the two would produce: C'' = C' - max(0, those).
It uses fitted rates, so it is a correction and not an exact test. 'uniform' and 'spread' data give C'' <= 0 by
construction and therefore test nothing; three mechanisms that the correction does not know are used instead:
'leftward' (spread to the previous position), 'product' (adjacent pairs where both rates are high) and 'distance2'
(pairs two positions apart, anywhere).
Predictions, written before the first run of 'repair':
3. Under the three unknown mechanisms, C'' is in the direction of the claim for fewer than 10 percent of profiles.
4. For a planted frame signal C'' equals C'; with 'uniform' adjacency of the same share added on top, C'' keeps at
   least half of the signal for most profiles.
"""
import sys
from pathlib import Path

import numpy as np

repo = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(repo))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402
from analysis import within_triplet_test as W  # noqa: E402

PROFILES, SIGMA, SHARE = 1000, 0.7, 0.005
MECHANISMS = ("uniform", "spread", "frame", "shifted")


def geometry(strand):
    """Statistic columns in window coordinates, frame blocks (column indices), adjacency in the molecule."""
    columns = np.arange(45) if strand == "minus" else np.r_[0:21, 27:45]
    segments = None if strand == "minus" else W.PLUS39_SEGMENTS
    frames = [W.make_blocks(len(columns), segments, 3, s) for s in (0, 1, 2)]
    pairs = {d: [(i, j) for i in range(len(columns)) for j in range(i + 1, len(columns))
                 if columns[j] - columns[i] == d] for d in (1, 2)}
    return columns, frames, pairs


def count_law(q):
    """Law of the number of errors when position j errs with probability q[j] on its own."""
    law = np.array([1.0])
    for p in q:
        law = np.convolve(law, (1 - p, p))
    return law


def mixture(q, f, forced, weights=None):
    """Margins, pair probabilities and count law when a share f of reads gets one of `forced` set to errors."""
    weights = np.full(len(forced), 1 / len(forced)) if weights is None else weights / weights.sum()
    parts = [(1 - f, q)]
    for block, share in zip(forced, weights):
        r = q.copy()
        r[list(block)] = 1.0
        parts.append((f * share, r))
    margin = sum(w * r for w, r in parts)
    pair = sum(w * np.outer(r, r) for w, r in parts)
    law = sum(w * count_law(r) for w, r in parts)
    return margin, pair, law


def spread(q, a, linked):
    """X_j = B_j or (B_{j-1} and A_j), with B independent(q) and A independent(a); linked[j]: j-1 is its neighbour."""
    n = len(q)
    add = np.where(linked, a, 0.0)
    margin = q.copy()
    margin[1:] = q[1:] + (1 - q[1:]) * q[:-1] * add[1:]
    pair = np.outer(margin, margin)
    for i in range(n - 1):
        if not linked[i + 1]:
            continue
        total = 0.0
        before = q[i - 1] if i else 0.0
        for b0, pb0 in ((0, 1 - before), (1, before)):
            for b1, pb1 in ((0, 1 - q[i]), (1, q[i])):
                for b2, pb2 in ((0, 1 - q[i + 1]), (1, q[i + 1])):
                    xi = 1.0 if b1 else (add[i] if b0 else 0.0)
                    xj = 1.0 if b2 else (add[i + 1] if b1 else 0.0)
                    total += pb0 * pb1 * pb2 * xi * xj
        pair[i, i + 1] = pair[i + 1, i] = total
    state = {0: np.array([1.0]), 1: np.array([0.0])}            # previous B -> law of the count so far
    for j in range(n):
        new = {0: np.zeros(j + 2), 1: np.zeros(j + 2)}
        for prev in (0, 1):
            law = state[prev]
            new[1][1:len(law) + 1] += q[j] * law                   # B_j = 1: X_j = 1
            hit = add[j] if prev else 0.0
            new[0][1:len(law) + 1] += (1 - q[j]) * hit * law       # B_j = 0, spread from j-1
            new[0][:len(law)] += (1 - q[j]) * (1 - hit) * law
        state = new
    return margin, pair, state[0] + state[1]


def fit(margin, law, kmax):
    """Weights of the conditional-Bernoulli law that gives these column margins with this law of the count."""
    w = margin / (1 - margin)
    for _ in range(200):
        pi = inclusion(w, kmax)
        have = law[:kmax + 1] @ pi
        step = (margin / (1 - margin)) / (have / (1 - have))
        w = w * step
        if np.abs(step - 1).max() < 1e-10:
            break
    return w


def inclusion(w, kmax):
    """pi[k, j] = P(position j in error | k errors) under the conditional-Bernoulli law."""
    e = W.elementary_symmetric(w, kmax)
    out = np.zeros((kmax + 1, len(w)))
    without = np.zeros((len(w), kmax + 1))                         # e_k of the weights without j
    without[:, 0] = 1.0
    for m in range(len(w)):
        keep = np.arange(len(w)) != m
        without[keep, 1:] = without[keep, 1:] + w[m] * without[keep, :-1]
    for k in range(1, kmax + 1):
        if e[k] > 0:
            out[k] = w * without[:, k - 1] / e[k]
    return out


def statistics(q, mechanism, f, columns, frames, pairs, kmax=14):
    """(C', D0, M) of one profile q (statistic columns only) under one mechanism."""
    linked = np.r_[False, np.diff(columns) == 1]
    if mechanism == "spread":
        margin, pair, law = spread(q, f / (q[:-1] * linked[1:]).sum(), linked)
    else:
        if mechanism == "uniform":
            forced = pairs[1]
        else:
            frame = frames[0] if mechanism == "frame" else frames[1]
            forced = [c for b in frame if len(b) == 3 for c in ((b[0], b[1]), (b[0], b[2]), (b[1], b[2]))]
        margin, pair, law = mixture(q, f, forced)
    law = law[:kmax + 1] / law[:kmax + 1].sum()                    # the tail above kmax is below 1e-6 here
    w = fit(margin, law, kmax)
    null = np.einsum("k,kij->ij", law, W.pair_inclusion_probabilities(w, kmax))
    np.fill_diagonal(pair, 0)
    d = [sum(pair[i, j] for b in frame for i in b for j in b if i < j)
         / sum(null[i, j] for b in frame for i in b for j in b if i < j) for frame in frames]
    inside = {(i, j) for b in frames[0] for i in b for j in b if i < j}
    top = bottom = 0.0
    for dist in (1, 2):
        a = [p for p in pairs[dist] if p in inside]
        b = [p for p in pairs[dist] if p not in inside]
        o_in, e_in = sum(pair[p] for p in a), sum(null[p] for p in a)
        o_out, e_out = sum(pair[p] for p in b), sum(null[p] for p in b)
        top += o_in - e_in * o_out / e_out
        bottom += e_in
    return d[0] - max(d[1], d[2]), d[0], top / bottom


def moments(q, mechanism, f, columns, frames, pairs, kmax=14):
    """(D per frame, B) of one profile under one mechanism; 'both' adds uniform pairs to a planted frame signal."""
    linked = np.r_[False, np.diff(columns) == 1]
    if mechanism in ("spread", "leftward"):
        if mechanism == "spread":
            margin, pair, law = spread(q, f / (q[:-1] * linked[1:]).sum(), linked)
        else:
            back = np.r_[False, linked[1:][::-1]]
            r = q[::-1]
            margin, pair, law = spread(r, f / (r[:-1] * back[1:]).sum(), back)
            margin, pair = margin[::-1], pair[::-1, ::-1]
    else:
        triplet = [c for b in frames[0] if len(b) == 3 for c in ((b[0], b[1]), (b[0], b[2]), (b[1], b[2]))]
        if mechanism == "uniform":
            margin, pair, law = mixture(q, f, pairs[1])
        elif mechanism == "product":
            margin, pair, law = mixture(q, f, pairs[1], np.array([q[i] * q[j] for i, j in pairs[1]]))
        elif mechanism == "distance2":
            margin, pair, law = mixture(q, f, pairs[2])
        elif mechanism == "frame":
            margin, pair, law = mixture(q, f, triplet)
        else:  # both: each with share f, at most one of the two per read
            margin, pair, law = mixture(q, 2 * f, triplet + pairs[1],
                                        np.r_[np.full(len(triplet), 1 / len(triplet)),
                                              np.full(len(pairs[1]), 1 / len(pairs[1]))])
    law = law[:kmax + 1] / law[:kmax + 1].sum()
    w = fit(margin, law, kmax)
    null = np.einsum("k,kij->ij", law, W.pair_inclusion_probabilities(w, kmax))
    np.fill_diagonal(pair, 0)
    d = [sum(pair[i, j] for b in frame for i in b for j in b if i < j)
         / sum(null[i, j] for b in frame for i in b for j in b if i < j) for frame in frames]
    inside = {(i, j) for b in frames[0] for i in b for j in b if i < j}
    across = [p for p in pairs[1] if p not in inside]
    return d, sum(pair[p] for p in across) / sum(null[p] for p in across)


def corrected(q, d, b, columns, frames, pairs):
    """C'' = C' minus what generic adjacency of the observed boundary excess would give, for this profile."""
    c = d[0] - max(d[1], d[2])
    predicted = 0.0
    if b > 1 + 1e-9:
        for mechanism in ("uniform", "spread"):
            f = SHARE
            for _ in range(3):                                      # secant steps: B is nearly linear in f
                d_model, b_model = moments(q, mechanism, f, columns, frames, pairs)
                f = min(0.2, f * (b - 1) / (b_model - 1))
            d_model, _ = moments(q, mechanism, f, columns, frames, pairs)
            predicted = max(predicted, d_model[0] - max(d_model[1], d_model[2]))
    return c, c - predicted


def repair(count=100):  # first tried with 300: past a 10 minute limit, stopped after one row
    print(f"large-sample values; share f = {SHARE:.1%}; {count} random position profiles per row, rate 3.76%\n")
    print(f"{'strand':6s} {'data':10s} {'mean B':>7s} {'claim direction: C\'':>20s} {'C\'\'':>6s} "
          f"{'C\' / frame: 5th, median, 95th':>32s} {'C\'\' / frame: 5th, median, 95th':>33s}")
    for strand in ("minus", "plus"):
        columns, frames, pairs = geometry(strand)
        rng = np.random.default_rng(K.seed_of("repair", strand))
        profiles = [profile(rng, 0.0376, SIGMA)[columns] for _ in range(count)]
        signal = []
        for q in profiles:
            d, _ = moments(q, "frame", SHARE, columns, frames, pairs)
            signal.append(d[0] - max(d[1], d[2]))
        for mechanism in ("uniform", "leftward", "product", "distance2", "frame", "both"):
            rows = []
            for q, ref in zip(profiles, signal):
                d, b = moments(q, mechanism, SHARE, columns, frames, pairs)
                c, c2 = corrected(q, d, b, columns, frames, pairs)
                rows.append((b, c > 1e-6 and d[0] > 1, c2 > 0.01 * ref and d[0] > 1, c / ref, c2 / ref))
            b, claim, claim2, x, y = np.array(rows).T
            cells = [f"{np.quantile(v, 0.05):10.3f} {np.median(v):10.3f} {np.quantile(v, 0.95):10.3f}" for v in (x, y)]
            print(f"{strand:6s} {mechanism:10s} {b.mean():7.3f} {claim.mean():20.0%} {claim2.mean():6.0%} "
                  f"{cells[0]} {cells[1]}", flush=True)
    print("\nthe claim direction after correction asks C'' above 1% of the planted signal, to leave out rounding")


def profile(rng, rate, sigma):
    q = np.exp(sigma * rng.standard_normal(45))
    q *= rate / q.mean()
    return q


def exact():
    print(f"large-sample values; added share f = {SHARE:.1%}; {PROFILES} random position profiles per row\n")
    print(f"{'strand':6s} {'rate':>5s} {'positions':>9s} {'mechanism':9s} "
          f"{'C>0, D0>1':>9s} {'C / C(frame): median, 5th, 95th':>32s} "
          f"{'M>0':>5s} {'M / M(frame): median, 5th, 95th':>32s}")
    for strand, rate, sigma, count in (("minus", 0.0376, SIGMA, PROFILES), ("plus", 0.0376, SIGMA, PROFILES),
                                       ("minus", 0.0184, SIGMA, PROFILES), ("minus", 0.0376, 0.0, 1),
                                       ("plus", 0.0376, 0.0, 1)):
        columns, frames, pairs = geometry(strand)
        rng = np.random.default_rng(K.seed_of("adjacent", strand, rate))
        values = {m: [] for m in MECHANISMS}
        for _ in range(count):
            q = profile(rng, rate, sigma)[columns]
            for m in MECHANISMS:
                values[m].append(statistics(q, m, SHARE, columns, frames, pairs))
        values = {m: np.array(v) for m, v in values.items()}
        for m in MECHANISMS:
            v, ref = values[m], values["frame"]
            claim = np.mean((v[:, 0] > 1e-9) & (v[:, 1] > 1 + 1e-9))
            cells = []
            for col in (0, 2):
                x = v[:, col] / ref[:, col]
                cells.append(f"{np.median(x):10.3f} {np.quantile(x, 0.05):10.3f} {np.quantile(x, 0.95):10.3f}")
            print(f"{strand:6s} {rate:5.2%} {'even' if sigma == 0 else 'uneven':>9s} {m:9s} {claim:9.0%} {cells[0]} "
                  f"{np.mean(v[:, 2] > 1e-9):5.0%} {cells[1]}", flush=True)


def check(work):
    """The two profiles with the largest and smallest large-sample C under 'uniform', through the compiled test."""
    engine = K.Engine(repo, work)
    name, strand, n, rate, f = "QTminusby5TU_NNN", "minus", 421907, 0.0376, 0.02
    columns, frames, pairs = geometry(strand)
    rng = np.random.default_rng(K.seed_of("adjacent-check"))
    candidates = [profile(rng, rate, SIGMA) for _ in range(200)]
    large = [statistics(q, "uniform", f, columns, frames, pairs)[0] for q in candidates]
    print(f"{n} reads, rate {rate:.2%}, added share {f:.0%} of adjacent pairs at random places (no frame), 40 draws\n")
    print(f"{'profile':22s} {'large-sample C':>14s} {'set':10s} {'C observed':>10s} {'(C-mean)/SD':>11s} {'D0':>6s} {'p':>6s}")
    for label, index in (("most positive of 200", int(np.argmax(large))), ("most negative of 200", int(np.argmin(large)))):
        q = candidates[index]
        rng = np.random.default_rng(K.seed_of("adjacent-data", label))
        odds = q / (1 - q)
        hit = rng.random((n, 45)) < odds / (1 + odds)
        chosen = np.flatnonzero(rng.random(n) < f)
        start = rng.integers(0, 44, len(chosen))
        hit[chosen, start] = True
        hit[chosen, start + 1] = True
        ref = engine.geometry[strand][0]
        letters = ((ref[13:58] + rng.integers(1, 4, hit.shape)) % 4).astype(np.uint8)
        letters[~hit] = 0
        mask = (hit.astype(np.uint64) << np.arange(45, dtype=np.uint64)).sum(1, dtype=np.uint64)
        ratios = engine.states(strand, np.ascontiguousarray(mask), np.ascontiguousarray(letters),
                               K.seed_of("adjacent-chain", label), 40)[0]
        d = ratios / ratios.mean(0, keepdims=True)
        c = d[:, :, 0] - np.maximum(d[:, :, 1], d[:, :, 2])
        for s, set_name in enumerate(("S0-model", "S0-anchor")):
            z = (c[0, s] - c[:, s].mean()) / c[:, s].std(ddof=1)
            print(f"{label:22s} {large[index]:14.4f} {set_name:10s} {c[0, s]:10.4f} {z:11.2f} {d[0, s, 0]:6.3f} "
                  f"{K._rank_p((c[:, s] - c[:, s].mean())):6.3f}", flush=True)


if __name__ == "__main__":
    if sys.argv[2] == "exact":
        exact()
    elif sys.argv[2] == "repair":
        repair()
    else:
        check(sys.argv[3])
