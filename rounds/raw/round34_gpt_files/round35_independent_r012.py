#!/usr/bin/env python3
"""Independent R0/R1/R2/C calculator from PREREG v0.17, section 5.

Input (stdin or --input): one tab-separated row per read:
    strand<TAB>set<TAB>x
where strand is 'minus' or 'plus', set is a non-empty label, and x is a
45-character string of 0/1 (1 = error at that window position).

The plus-strand hexamer (window positions 22--27; x[21:27]) is excluded.
No Monte Carlo draws are used: the conditional-Bernoulli expectation is
computed exactly from elementary symmetric polynomials.

Output: CSV with one row per (strand, set), sorted by strand then set.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from itertools import combinations
from typing import Dict, Iterable, List, Sequence, Tuple

# Registered position-weight clipping in PREREG section 5.
Q_MIN = 1e-6
Q_MAX = 0.999


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", help="Input TSV; default is stdin")
    return parser.parse_args()


def read_rows(handle: Iterable[str]) -> Dict[Tuple[str, str], List[Tuple[int, ...]]]:
    groups: Dict[Tuple[str, str], List[Tuple[int, ...]]] = defaultdict(list)
    for line_no, raw in enumerate(handle, start=1):
        line = raw.rstrip("\r\n")
        if not line:
            continue
        fields = line.split("\t")
        # Permit a conventional header, but never silently skip malformed data.
        if not groups and fields == ["strand", "set", "x"]:
            continue
        if len(fields) != 3:
            raise ValueError(f"line {line_no}: expected 3 tab-separated fields")
        strand, set_name, x = fields
        if strand not in ("minus", "plus"):
            raise ValueError(f"line {line_no}: strand must be 'minus' or 'plus'")
        if not set_name:
            raise ValueError(f"line {line_no}: set label must not be empty")
        if len(x) != 45 or any(ch not in "01" for ch in x):
            raise ValueError(f"line {line_no}: x must be exactly 45 characters of 0/1")
        groups[(strand, set_name)].append(tuple(1 if ch == "1" else 0 for ch in x))
    if not groups:
        raise ValueError("no read rows found")
    return groups


def geometry(strand: str) -> Tuple[List[int], List[List[int]]]:
    """Return original x-column indices used, and segment ranges in compact space."""
    if strand == "minus":
        return list(range(45)), [list(range(45))]
    # Plus: omit the six-nt hexamer at x positions 21..26 and reset frame at
    # the two triplet segments (21 nt before, 18 nt after the hexamer).
    columns = list(range(0, 21)) + list(range(27, 45))
    segments = [list(range(0, 21)), list(range(21, 39))]
    return columns, segments


def frame_pairs(segments: Sequence[Sequence[int]], offset: int) -> List[Tuple[int, int]]:
    """All unordered position pairs within triplets shifted by offset 0, 1, or 2."""
    pairs: List[Tuple[int, int]] = []
    for segment in segments:
        for start in range(offset, len(segment) - 2, 3):
            block = segment[start : start + 3]
            if len(block) != 3:
                continue
            pairs.extend(combinations(block, 2))
    return pairs


def elementary_symmetric(weights: Sequence[float], degree: int) -> float:
    """Return e_degree(weights), using a descending in-place DP."""
    if degree < 0:
        return 0.0
    if degree == 0:
        return 1.0
    if degree > len(weights):
        return 0.0
    e = [0.0] * (degree + 1)
    e[0] = 1.0
    seen = 0
    for weight in weights:
        seen += 1
        upper = min(degree, seen)
        for d in range(upper, 0, -1):
            e[d] += weight * e[d - 1]
    return e[degree]


def pair_inclusion_probability(
    weights: Sequence[float], k: int, i: int, j: int, denominator: float
) -> float:
    """P(i and j are errors | exactly k errors) under conditional Bernoulli."""
    if k < 2:
        return 0.0
    reduced = [w for pos, w in enumerate(weights) if pos != i and pos != j]
    numerator = weights[i] * weights[j] * elementary_symmetric(reduced, k - 2)
    if denominator <= 0.0:
        return 0.0
    return numerator / denominator


def expected_frame_counts(weights: Sequence[float], pairs_by_frame: Sequence[Sequence[Tuple[int, int]]], k: int) -> Tuple[float, float, float]:
    """Exact per-read E[T_r | k_r] for the three registered frames."""
    if k < 2:
        return (0.0, 0.0, 0.0)
    denom = elementary_symmetric(weights, k)
    if denom <= 0.0:
        raise ArithmeticError("conditional-Bernoulli normalizer is zero")
    expected: List[float] = []
    for pairs in pairs_by_frame:
        total = 0.0
        for i, j in pairs:
            total += pair_inclusion_probability(weights, k, i, j, denom)
        expected.append(total)
    return (expected[0], expected[1], expected[2])


def calculate_group(strand: str, rows: Sequence[Tuple[int, ...]]) -> Tuple[int, float, float, float, float]:
    columns, segments = geometry(strand)
    compact = [[row[j] for j in columns] for row in rows]
    n_reads = len(compact)
    n_positions = len(columns)

    # q_j is pooled over the reads in this (strand, set) group, using only
    # the triplet positions. The plus hexamer is absent from 'columns'.
    q = [sum(read[j] for read in compact) / n_reads for j in range(n_positions)]
    q = [min(Q_MAX, max(Q_MIN, value)) for value in q]
    weights = [value / (1.0 - value) for value in q]

    pairs_by_frame = [frame_pairs(segments, offset) for offset in (0, 1, 2)]
    observed = [0, 0, 0]
    expected_totals = [0.0, 0.0, 0.0]
    expected_cache: Dict[int, Tuple[float, float, float]] = {}

    for read in compact:
        k = sum(read)
        for frame, pairs in enumerate(pairs_by_frame):
            observed[frame] += sum(read[i] * read[j] for i, j in pairs)
        if k not in expected_cache:
            expected_cache[k] = expected_frame_counts(weights, pairs_by_frame, k)
        per_read_expected = expected_cache[k]
        for frame in range(3):
            expected_totals[frame] += per_read_expected[frame]

    ratios: List[float] = []
    for obs, exp in zip(observed, expected_totals):
        ratios.append(obs / exp if exp > 0.0 else math.nan)
    r0, r1, r2 = ratios
    c = r0 - max(r1, r2) if all(math.isfinite(v) for v in ratios) else math.nan
    return n_reads, r0, r1, r2, c


def main() -> int:
    args = parse_args()
    if args.input:
        try:
            handle = open(args.input, "r", encoding="utf-8", newline="")
        except OSError as exc:
            print(f"error: cannot open input: {exc}", file=sys.stderr)
            return 2
    else:
        handle = sys.stdin

    try:
        groups = read_rows(handle)
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(["strand", "set", "N", "R0", "R1", "R2", "C"])
        for (strand, set_name), rows in sorted(groups.items(), key=lambda item: (item[0][0], item[0][1])):
            n, r0, r1, r2, c = calculate_group(strand, rows)
            fmt = lambda value: f"{value:.10f}" if math.isfinite(value) else "NA"
            writer.writerow([strand, set_name, n, fmt(r0), fmt(r1), fmt(r2), fmt(c)])
    except (ValueError, ArithmeticError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    finally:
        if args.input and 'handle' in locals():
            handle.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
