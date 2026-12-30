#!/usr/bin/env python3
"""
Independent reference implementation of the Round-35 conditional randomisation test.

It deliberately does NOT import the repository's conditional engine or its read-set code.
It implements:
  * the 74-nt reference reconstruction from the supplied 45 window characters;
  * S0-anchor selection (saving == 0) by an independent edit-distance DP;
  * a symmetric 2x2 substitution-swap Markov kernel preserving row totals and
    (window-position, product-letter) margins;
  * the parallel Besag-Clifford construction (one hub, then independent chains);
  * R0, R1, R2 and C from the conditional-Bernoulli expectations in PREREG section 5.

Input:
  strand<TAB>x
or
  file_id<TAB>strand<TAB>x

x has exactly 45 characters. '-' means match to the reference; A/C/G/T is the
product base at an error position and must differ from the reference base.
The input represents D2/74-nt reads before S0-anchor selection; primer/index
context outside the 74-nt span is not represented. The reconstructed raw span
is checked for the registered primer occurrences. If actual records contain
external context that changes repeated-primer status, that status must be
provided as part of an expanded input format before using this as an analysis.

This is a slow correctness/reference implementation, not a production runner
for 100k-500k reads x 9,999 draws. The C implementation should be benchmarked
and independently compared against this code on fixed small inputs.
"""
from __future__ import annotations

import argparse
import csv
import functools
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np

BASES = "ACGT"
BIDX = {b: i for i, b in enumerate(BASES)}
LEFT = "GATGCCATGCCGACCC"
RIGHT = "CGGTTGGCAGCCC"
LENGTH = 74
WINDOW_START, WINDOW_STOP = 13, 58
REFERENCES = {
    "minus": "GGGCTGCCAACCGGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCGGGTCGGCATGGCATC",
    "plus":  "GGGCTGCCAACCGGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCGGGTCGGCATGGCATC",
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


def overlapping_starts(s: str, needle: str) -> List[int]:
    out = []
    at = s.find(needle)
    while at >= 0:
        out.append(at)
        at = s.find(needle, at + 1)
    return out


def edit_cost_and_optima_capped(ref: str, read: str) -> Tuple[int, int]:
    """Global unit-cost edit distance and number of optimal paths, capped at 2."""
    n, m = len(ref), len(read)
    prev_cost = list(range(m + 1))
    prev_n = [1] * (m + 1)
    for i in range(1, n + 1):
        curr_cost = [i] + [0] * m
        curr_n = [1] + [0] * m
        for j in range(1, m + 1):
            opts = (
                (prev_cost[j - 1] + (ref[i - 1] != read[j - 1]), prev_n[j - 1]),
                (prev_cost[j] + 1, prev_n[j]),
                (curr_cost[j - 1] + 1, curr_n[j - 1]),
            )
            best = min(v for v, _ in opts)
            ways = sum(w for v, w in opts if v == best)
            curr_cost[j] = best
            curr_n[j] = min(2, ways)
        prev_cost, prev_n = curr_cost, curr_n
    return prev_cost[m], prev_n[m]


def span_from_row(strand: str, row: Sequence[int]) -> str:
    """Reconstruct the 74-nt reference-oriented span. -1 is a match; 0..3 are product letters."""
    ref = REFERENCES[strand]
    chars = list(ref)
    for j, code in enumerate(row):
        if code >= 0:
            chars[WINDOW_START + j] = BASES[int(code)]
    return "".join(chars)


@functools.lru_cache(maxsize=250_000)
def row_selection_cached(strand: str, row_tuple: Tuple[int, ...]) -> Tuple[bool, bool, str]:
    """
    Return (S0-anchor, S0-model, reason) for one reconstructed 74-nt D2 span.
    S0-anchor: D2, no repeated primer, and saving == 0.
    S0-model: the sole optimal alignment is the diagonal (gap-free) alignment.
    """
    ref = REFERENCES[strand]
    span = span_from_row(strand, row_tuple)
    raw = reverse_complement(span)

    left = overlapping_starts(raw, LEFT)
    right = overlapping_starts(raw, RIGHT)
    if len(left) > 1 or len(right) > 1:
        return False, False, "primer_repeat"
    if not left or not right:
        return False, False, "not_D2"
    extracted = raw[left[0]:right[0] + len(RIGHT)]
    if len(extracted) != LENGTH:
        return False, False, "not_D2"
    product = reverse_complement(extracted)
    if product != span:
        return False, False, "not_D2_or_first_occurrence"

    mismatch = sum(a != b for a, b in zip(ref, span))
    cost, n_opt = edit_cost_and_optima_capped(ref, span)
    saving = mismatch - cost
    anchor = saving == 0
    model = anchor and n_opt == 1
    return anchor, model, "in" if anchor else "gap_cheaper"


def selected_rows(strand: str, matrix: np.ndarray) -> Tuple[np.ndarray, np.ndarray, Dict[str, int]]:
    keep_anchor = np.zeros(matrix.shape[0], dtype=bool)
    keep_model = np.zeros(matrix.shape[0], dtype=bool)
    reasons: Dict[str, int] = {}
    for i, row in enumerate(matrix):
        a, m, reason = row_selection_cached(strand, tuple(int(x) for x in row))
        keep_anchor[i] = a
        keep_model[i] = m
        reasons[reason] = reasons.get(reason, 0) + 1
    if np.any(keep_model & ~keep_anchor):
        raise AssertionError("S0-model must be a subset of S0-anchor")
    return keep_anchor, keep_model, reasons


def make_blocks(n_positions: int, segments: Sequence[Tuple[int, int]], shift: int) -> List[Tuple[int, ...]]:
    """Full triplets wholly inside each segment; any unused position is a singleton."""
    blocks: List[Tuple[int, ...]] = []
    used = set()
    for start, stop in segments:
        pos = start + shift
        while pos + 3 <= stop:
            block = tuple(range(pos, pos + 3))
            blocks.append(block)
            used.update(block)
            pos += 3
    for j in range(n_positions):
        if j not in used:
            blocks.append((j,))
    return sorted(blocks, key=lambda b: b[0])


def elementary_symmetric(weights: np.ndarray, degree: int) -> np.ndarray:
    e = np.zeros(degree + 1, dtype=float)
    e[0] = 1.0
    for w in weights:
        if degree:
            e[1:] += float(w) * e[:-1].copy()
    return e


def expected_pairs_by_k(weights: np.ndarray, blocks: Sequence[Sequence[int]], kmax: int) -> np.ndarray:
    """
    Exact E[T | k] for T=sum_b choose(number of errors in block b,2),
    under conditional-Bernoulli weights. Dynamic program over block counts.
    """
    tmax = sum(len(b) * (len(b) - 1) // 2 for b in blocks)
    dp = np.zeros((kmax + 1, tmax + 1), dtype=float)
    dp[0, 0] = 1.0
    for block in blocks:
        e = elementary_symmetric(weights[np.asarray(block, dtype=int)], len(block))
        nxt = np.zeros_like(dp)
        for count in range(len(block) + 1):
            t = count * (count - 1) // 2
            if count > kmax or e[count] == 0:
                continue
            nxt[count:, t:] += e[count] * dp[:kmax + 1 - count, :tmax + 1 - t]
        dp = nxt
    denom = dp.sum(axis=1)
    numer = (dp * np.arange(tmax + 1, dtype=float)[None, :]).sum(axis=1)
    out = np.zeros(kmax + 1, dtype=float)
    ok = denom > 0
    out[ok] = numer[ok] / denom[ok]
    return out


def strand_geometry(strand: str):
    if strand == "minus":
        return np.arange(45, dtype=int), [(0, 45)]
    return np.r_[0:21, 27:45].astype(int), [(0, 21), (21, 39)]


def frame_scan_C(strand: str, matrix: np.ndarray) -> Dict[str, float]:
    """
    Independent implementation of R0, R1, R2 and C.
    matrix is n_reads x 45; -1=match, 0..3=product base.
    """
    if matrix.ndim != 2 or matrix.shape[1] != 45:
        raise ValueError("matrix must have 45 columns")
    cols, segments = strand_geometry(strand)
    trip = matrix[:, cols] >= 0
    if len(matrix) == 0:
        return {"N": 0, "R0": math.nan, "R1": math.nan, "R2": math.nan, "C": math.nan}
    q = np.clip(trip.mean(axis=0), 1e-6, 0.999)
    weights = q / (1.0 - q)
    k = trip.sum(axis=1).astype(int)
    kmax = int(k.max(initial=0))
    n_by_k = np.bincount(k, minlength=kmax + 1).astype(float)

    ratios = []
    for shift in (0, 1, 2):
        blocks = make_blocks(len(cols), segments, shift)
        expected_by_k = expected_pairs_by_k(weights, blocks, kmax)
        expected = float(np.dot(n_by_k, expected_by_k))
        observed = 0.0
        for block in blocks:
            if len(block) > 1:
                c = trip[:, np.asarray(block, dtype=int)].sum(axis=1)
                observed += float(np.sum(c * (c - 1) / 2.0))
        ratios.append(observed / expected if expected > 0 else math.nan)
    c_value = ratios[0] - max(ratios[1], ratios[2]) if all(math.isfinite(x) for x in ratios) else math.nan
    return {"N": int(len(matrix)), "R0": ratios[0], "R1": ratios[1], "R2": ratios[2], "C": c_value}


def error_cells(matrix: np.ndarray, movable_columns: Sequence[int] | None = None) -> List[Tuple[int, int]]:
    if movable_columns is None:
        sub = matrix
        offset = 0
    else:
        cols = np.asarray(movable_columns, dtype=int)
        sub = matrix[:, cols]
        offset = 0
    rr, cc = np.nonzero(sub >= 0)
    if movable_columns is not None:
        cc = np.asarray(movable_columns, dtype=int)[cc]
    return list(zip(rr.tolist(), cc.tolist()))


def attempt_symmetric_swap(matrix: np.ndarray, cells: List[Tuple[int, int]], strand: str,
                           rng: np.random.Generator) -> bool:
    """
    One symmetric proposal:
      - choose an unordered pair of occupied cells uniformly among all M choose 2 pairs;
      - if they are in different rows and same position, swap their product letters;
      - if they are in different rows and different positions, exchange the two error
        positions between rows (letters travel with their original position categories);
      - reject if the proposed state makes either affected row fail S0-anchor.

    Every accepted proposal is an involution. Since M is fixed, the forward and reverse
    proposal probabilities are equal. Invalid proposals are self-loops.
    """
    m = len(cells)
    if m < 2:
        return False
    ia, ib = rng.choice(m, size=2, replace=False)
    r1, p1 = cells[int(ia)]
    r2, p2 = cells[int(ib)]
    if r1 == r2:
        return False

    a = int(matrix[r1, p1])
    b = int(matrix[r2, p2])
    if a < 0 or b < 0:
        raise AssertionError("occupied-cell list is stale")

    if p1 == p2:
        if a == b:
            return False
        matrix[r1, p1], matrix[r2, p2] = b, a
        ok1 = row_selection_cached(strand, tuple(int(x) for x in matrix[r1]))[0]
        ok2 = row_selection_cached(strand, tuple(int(x) for x in matrix[r2]))[0]
        if ok1 and ok2:
            return True
        matrix[r1, p1], matrix[r2, p2] = a, b
        return False

    # Position exchange: destinations must be empty in the opposite rows.
    if matrix[r1, p2] >= 0 or matrix[r2, p1] >= 0:
        return False
    matrix[r1, p1], matrix[r1, p2] = -1, b
    matrix[r2, p2], matrix[r2, p1] = -1, a
    ok1 = row_selection_cached(strand, tuple(int(x) for x in matrix[r1]))[0]
    ok2 = row_selection_cached(strand, tuple(int(x) for x in matrix[r2]))[0]
    if ok1 and ok2:
        cells[int(ia)] = (r1, p2)
        cells[int(ib)] = (r2, p1)
        return True

    # Reverse the proposed move.
    matrix[r1, p2], matrix[r1, p1] = -1, a
    matrix[r2, p1], matrix[r2, p2] = -1, b
    return False


def margins(matrix: np.ndarray):
    row_sums = (matrix >= 0).sum(axis=1)
    col_letter = np.zeros((45, 4), dtype=int)
    for j in range(45):
        for a in range(4):
            col_letter[j, a] = np.sum(matrix[:, j] == a)
    return row_sums, col_letter


def same_margins(a, b) -> bool:
    return np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def run_steps(matrix: np.ndarray, cells: List[Tuple[int, int]], strand: str,
              n_steps: int, rng: np.random.Generator) -> Tuple[int, int]:
    accepted = 0
    for _ in range(n_steps):
        accepted += int(attempt_symmetric_swap(matrix, cells, strand, rng))
    return accepted, n_steps


def parse_input(path: Path) -> Dict[Tuple[str, str], List[np.ndarray]]:
    groups: Dict[Tuple[str, str], List[np.ndarray]] = {}
    with path.open(encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) == 2:
                file_id, strand, seq = "dataset", parts[0], parts[1]
            elif len(parts) == 3:
                file_id, strand, seq = parts
            else:
                raise ValueError(f"line {lineno}: expected 2 or 3 tab-separated fields")
            if strand not in REFERENCES:
                raise ValueError(f"line {lineno}: strand must be 'minus' or 'plus'")
            if len(seq) != 45 or any(c not in "-ACGT" for c in seq):
                raise ValueError(f"line {lineno}: x must be exactly 45 characters from '-ACGT'")
            ref_window = REFERENCES[strand][WINDOW_START:WINDOW_STOP]
            row = np.full(45, -1, dtype=np.int8)
            for j, char in enumerate(seq):
                if char != "-":
                    if char == ref_window[j]:
                        raise ValueError(f"line {lineno}: {char} at position {j+1} equals reference; use '-'")
                    row[j] = BIDX[char]
            groups.setdefault((file_id, strand), []).append(row)
    return groups


def one_group(file_id: str, strand: str, raw_matrix: np.ndarray, draws: int,
              moves_per_error: float, seed: int, hold_hexamer: bool = False) -> Dict[str, object]:
    anchor, model, reasons = selected_rows(strand, raw_matrix)
    obs = np.ascontiguousarray(raw_matrix[anchor].copy())
    if len(obs) < 2:
        raise ValueError(f"{file_id}/{strand}: fewer than two S0-anchor reads")
    movable_columns = np.arange(45, dtype=int)
    if strand == "plus" and hold_hexamer:
        movable_columns = np.r_[0:21, 27:45].astype(int)
    cells0 = error_cells(obs, movable_columns)
    if len(cells0) < 2:
        raise ValueError(f"{file_id}/{strand}: fewer than two substitutions in S0-anchor")
    m = len(cells0)
    n_steps = max(1, int(round(moves_per_error * m)))
    rng = np.random.default_rng(seed)
    row0, col0 = margins(obs)

    # First leg: observed -> hub.
    hub = obs.copy()
    hub_cells = cells0.copy()
    first_acc, _ = run_steps(hub, hub_cells, strand, n_steps, rng)
    if not same_margins(margins(hub), (row0, col0)):
        raise AssertionError("first leg changed a conditioned margin")
    if not all(row_selection_cached(strand, tuple(int(x) for x in row))[0] for row in hub):
        raise AssertionError("first leg left S0-anchor")

    # The observed state and each independent chain from the hub are exchangeable
    # under the uniform conditional law because the transition kernel is symmetric.
    states: List[np.ndarray] = [obs]
    accepted = [first_acc]
    for _ in range(draws):
        state = hub.copy()
        cells = hub_cells.copy()
        n_acc, _ = run_steps(state, cells, strand, n_steps, rng)
        if not same_margins(margins(state), (row0, col0)):
            raise AssertionError("a draw changed a conditioned margin")
        states.append(state)
        accepted.append(n_acc)

    values = np.full((draws + 1, 2), np.nan, dtype=float)  # columns: model, anchor
    r0s = np.full_like(values, np.nan)
    sizes = np.zeros((draws + 1, 2), dtype=int)
    for b, state in enumerate(states):
        ka, km, _ = selected_rows(strand, state)
        for si, keep in enumerate((km, ka)):
            if np.any(keep):
                result = frame_scan_C(strand, np.ascontiguousarray(state[keep]))
                values[b, si] = result["C"]
                r0s[b, si] = result["R0"]
                sizes[b, si] = result["N"]

    summaries = {}
    for si, name in enumerate(("S0-model", "S0-anchor")):
        v = values[1:, si]
        finite = v[np.isfinite(v)]
        v0 = values[0, si]
        summaries[name] = {
            "n_observed": int(sizes[0, si]),
            "C_observed": None if not math.isfinite(v0) else float(v0),
            "null_mean": None if not len(finite) else float(np.mean(finite)),
            "null_sd": None if len(finite) < 2 else float(np.std(finite, ddof=1)),
            "null_q95": None if not len(finite) else float(np.quantile(finite, 0.95)),
            "p_upper_C": None if not math.isfinite(v0) else float((1 + np.sum(finite >= v0)) / (draws + 1)),
        }

    # Joint, sign-constrained max over both primary sets for this file.
    mu_c = np.nanmean(values, axis=0)
    sd_c = np.nanstd(values, axis=0, ddof=1)
    mu_r0 = np.nanmean(r0s, axis=0)
    z = np.full_like(values, -np.inf)
    for si in range(2):
        if math.isfinite(sd_c[si]) and sd_c[si] > 0 and math.isfinite(mu_r0[si]):
            eligible = np.isfinite(values[:, si]) & np.isfinite(r0s[:, si]) & (values[:, si] > 0) & (r0s[:, si] > mu_r0[si])
            z[eligible, si] = (values[eligible, si] - mu_c[si]) / sd_c[si]
    joint_t = np.max(z, axis=1)
    p_joint = float((1 + np.sum(joint_t[1:] >= joint_t[0])) / (draws + 1))

    return {
        "file_id": file_id,
        "strand": strand,
        "n_input": int(len(raw_matrix)),
        "n_anchor_observed": int(len(obs)),
        "n_model_observed": int(model[anchor].sum()),
        "rejected_before_anchor": reasons,
        "n_substitutions_anchor": int(m),
        "hexamer_conditioning": ("held_fixed" if strand == "plus" and hold_hexamer else
                                 "moved_with_other_window_columns" if strand == "plus" else "not_applicable"),
        "moves_per_parallel_leg": int(n_steps),
        "hub_accepted_moves": int(first_acc),
        "mean_accepted_moves_per_draw": float(np.mean(accepted[1:])),
        "draws": int(draws),
        "summaries": summaries,
        "p_joint_two_sets_sign_constrained": p_joint,
        "joint_T_observed": None if not math.isfinite(joint_t[0]) else float(joint_t[0]),
        "note": "reference implementation; not optimized for production-sized data",
        "_values": values.tolist(),
        "_r0s": r0s.tolist(),
    }


def combine_global(results: List[Dict[str, object]], draws: int) -> Dict[str, object]:
    """
    Holm family-wise adjustment over the file-level p-values.
    Each file-level p-value already uses a joint max over S0-model and S0-anchor.
    Holm does not require independence between files.
    """
    rows = []
    for r in results:
        p = float(r["p_joint_two_sets_sign_constrained"])
        rows.append((p, f'{r["file_id"]}/{r["strand"]}'))
    rows.sort()
    m = len(rows)
    adjusted = []
    running = 0.0
    for rank, (p, label) in enumerate(rows):
        candidate = min(1.0, (m - rank) * p)
        running = max(running, candidate)
        adjusted.append({"file_strand": label, "p_raw": p, "p_holm": running,
                         "reject_at_0.05": running <= 0.05})
    return {"groups": m, "within_file_tests": 2 * m,
            "familywise_method": "Holm step-down on file-level joint p-values; no independence across files required",
            "adjusted": adjusted, "draws_per_file": draws}


def self_test() -> None:
    # Exact DP check against enumeration for a small weighted example.
    w = np.array([0.3, 0.7, 1.2, 0.4, 0.9])
    blocks = [(0, 1, 2), (3, 4)]
    got = expected_pairs_by_k(w, blocks, 5)
    for k in range(6):
        vals, probs = [], []
        subsets = list(itertools.combinations(range(5), k))
        den = sum(math.prod(w[j] for j in s) for s in subsets)
        for s in subsets:
            weight = math.prod(w[j] for j in s)
            t = sum(sum(j in s for j in b) * (sum(j in s for j in b) - 1) / 2 for b in blocks)
            vals.append(t); probs.append(weight / den if den else 0)
        want = sum(a * b for a, b in zip(vals, probs)) if den else 0.0
        if abs(got[k] - want) > 1e-12:
            raise AssertionError((k, got[k], want))

    # No-error rows must pass both registered sets for both references.
    for strand in ("minus", "plus"):
        blank = np.full(45, -1, dtype=np.int8)
        a, m, why = row_selection_cached(strand, tuple(blank))
        assert a and m, (strand, why)

    # A reversible move preserves row sums and position-letter margins, and selection.
    strand = "minus"
    rng = np.random.default_rng(20261230)
    refw = REFERENCES[strand][WINDOW_START:WINDOW_STOP]
    mat = np.full((50, 45), -1, dtype=np.int8)
    for i in range(50):
        for j in rng.choice(45, size=2, replace=False):
            options = [b for b in range(4) if BASES[b] != refw[j]]
            mat[i, j] = int(rng.choice(options))
    anchor, _, _ = selected_rows(strand, mat)
    mat = mat[anchor].copy()
    before = margins(mat)
    cells = error_cells(mat)
    for _ in range(5000):
        attempt_symmetric_swap(mat, cells, strand, rng)
    assert same_margins(margins(mat), before)
    assert all(row_selection_cached(strand, tuple(int(x) for x in row))[0] for row in mat)
    print("self-test: exact DP and reversible-margin/selection invariants passed")


def main():
    ap = argparse.ArgumentParser(description="Independent Round-35 conditional sampler")
    ap.add_argument("input", nargs="?", help="TSV: strand<TAB>x or file_id<TAB>strand<TAB>x")
    ap.add_argument("--draws", type=int, default=9999)
    ap.add_argument("--moves-per-error", type=float, default=2.0,
                    help="attempted unordered error-pair proposals per movable substitution per parallel leg")
    ap.add_argument("--hold-hexamer", action="store_true",
                    help="on the plus strand, keep x[21:27] fixed and exchange only the 39 triplet columns")
    ap.add_argument("--seed", type=int, default=3512)
    ap.add_argument("--out", default="-", help="JSON output path, or '-' for stdout")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        self_test()
        return
    if not args.input:
        ap.error("input TSV is required unless --self-test is used")
    if args.draws < 99:
        ap.error("use at least 99 draws for a 5% Monte Carlo test")
    if args.moves_per_error <= 0:
        ap.error("--moves-per-error must be positive")

    groups = parse_input(Path(args.input))
    results = []
    t0 = time.time()
    for g, ((file_id, strand), rows) in enumerate(sorted(groups.items())):
        raw = np.asarray(rows, dtype=np.int8)
        result = one_group(file_id, strand, raw, args.draws, args.moves_per_error,
                           args.seed + 1009 * g, hold_hexamer=args.hold_hexamer)
        results.append(result)
        print(f"{file_id}/{strand}: anchor {result['n_anchor_observed']}/{result['n_input']}, "
              f"model {result['n_model_observed']}, "
              f"C_model={result['summaries']['S0-model']['C_observed']}, "
              f"C_anchor={result['summaries']['S0-anchor']['C_observed']}, "
              f"p_joint={result['p_joint_two_sets_sign_constrained']:.5g}", file=sys.stderr)

    global_result = combine_global(results, args.draws)
    # Omit raw draw arrays in the compact output file; they are retained only for the joint rank calculation.
    compact = []
    for r in results:
        compact.append({k: v for k, v in r.items() if not k.startswith("_")})
    payload = {"method": "parallel Besag-Clifford conditional randomisation",
               "conditional_margins": "per-read substitution count; per-window-position/product-letter counts",
               "transition": "uniform unordered pair of movable occupied cells; involutive swap; reject if either row fails S0-anchor",
               "familywise_rule": "joint max of S0-model/S0-anchor within each file, then Holm across files",
               "groups": compact, "global_familywise": global_result,
               "elapsed_seconds": time.time() - t0}
    out_text = json.dumps(payload, indent=2, allow_nan=False)
    if args.out == "-":
        print(out_text)
    else:
        Path(args.out).write_text(out_text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
