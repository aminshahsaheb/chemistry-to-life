#!/usr/bin/env python3
"""Independent expected-table generator for the 62 synthetic Round-30 reads.

Standard library only. Does not import the chemistry-to-life repository.
Input: TSV with columns id, strand, read (read is in FASTA-record orientation).
Output: TSV with columns set, strand, table, key, value.

The membership rules and matrix summaries are reimplemented from the written
PREREG definitions. The DP counts all optimal Levenshtein paths, so the
strict gap-free rule is checked independently of the project aligner.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

LEFT = "GATGCCATGCCGACCC"
RIGHT = "CGGTTGGCAGCCC"
BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
REFERENCES = {
    "minus": "GGGCTGCCAACCGGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCGGGTCGGCATGGCATC",
    "plus": "GGGCTGCCAACCGGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCGGGTCGGCATGGCATC",
}
MATRIX_SETS = ("S0-direct", "S0-direct-norepeat", "S0-model", "S1")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def occurrences(sequence: str, site: str) -> list[int]:
    found = []
    start = sequence.find(site)
    while start >= 0:
        found.append(start)
        start = sequence.find(site, start + 1)  # overlapping occurrences count
    return found


def primer_candidates(sequence: str, site: str) -> list[int]:
    half = len(site) // 2
    found = set()
    for part, offset in ((site[:half], 0), (site[half:], half)):
        for at in occurrences(sequence, part):
            start = at - offset
            window = sequence[start:start + len(site)] if start >= 0 else ""
            if len(window) == len(site) and sum(a != b for a, b in zip(window, site)) <= 1:
                found.add(start)
    return sorted(found)


def optimal_cost_and_path_count(reference: str, read: str) -> tuple[int, int]:
    """Levenshtein unit cost and exact count of optimal alignment paths."""
    n, m = len(reference), len(read)
    cost = [[0] * (m + 1) for _ in range(n + 1)]
    paths = [[1] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        cost[i][0] = i
        paths[i][0] = 1
    for j in range(m + 1):
        cost[0][j] = j
        paths[0][j] = 1
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            values = (
                cost[i - 1][j - 1] + (reference[i - 1] != read[j - 1]),
                cost[i - 1][j] + 1,
                cost[i][j - 1] + 1,
            )
            best = min(values)
            cost[i][j] = best
            paths[i][j] = sum(
                count
                for count, value in zip(
                    (paths[i - 1][j - 1], paths[i - 1][j], paths[i][j - 1]),
                    values,
                )
                if value == best
            )
    return cost[n][m], paths[n][m]


def is_strict_gap_free(reference: str, span: str) -> bool:
    if not span or set(span) - set(BASES):
        return False
    optimum, n_optimal = optimal_cost_and_path_count(reference, span)
    if len(span) != len(reference):
        return False
    hamming = sum(a != b for a, b in zip(reference, span))
    # For equal-length strings the diagonal alignment is the sole gap-free path.
    return n_optimal == 1 and optimum == hamming


def authors_span(record: str) -> str | None:
    if LEFT not in record or RIGHT not in record:
        return None
    left = record.index(LEFT)
    right = record.index(RIGHT)
    span = record[left:right + len(RIGHT)]
    return reverse_complement(span) if len(span) == 74 else None


def classify(record: str, strand: str) -> dict:
    valid = bool(record) and not (set(record) - set(BASES))
    left = occurrences(record, LEFT)
    right = occurrences(record, RIGHT)
    repeat = len(left) > 1 or len(right) > 1
    d2_span = authors_span(record)
    d2 = d2_span is not None
    s0_direct = d2 and valid
    s0_direct_norepeat = s0_direct and not repeat
    s0_model = (
        s0_direct_norepeat
        and is_strict_gap_free(REFERENCES[strand], d2_span)
    )

    left_candidates = primer_candidates(record, LEFT)
    right_candidates = primer_candidates(record, RIGHT)
    s1_span = None
    s1 = False
    if (
        valid
        and len(left_candidates) == 1
        and len(right_candidates) == 1
        and left_candidates[0] + len(LEFT) <= right_candidates[0]
        and right_candidates[0] + len(RIGHT) - left_candidates[0] == 74
    ):
        s1_span = reverse_complement(
            record[left_candidates[0]:right_candidates[0] + len(RIGHT)]
        )
        s1 = is_strict_gap_free(REFERENCES[strand], s1_span)

    return {
        "valid": valid,
        "d2": d2,
        "d2_span": d2_span,
        "d2_repeat": d2 and repeat,
        "s0_direct": s0_direct,
        "s0_direct_norepeat": s0_direct_norepeat,
        "s0_model": s0_model,
        "s1": s1,
        "s1_span": s1_span,
    }


def triplet_blocks(strand: str) -> list[list[int]]:
    if strand == "minus":
        starts = range(0, 45, 3)
    else:
        starts = (0, 3, 6, 9, 12, 15, 18, 27, 30, 33, 36, 39, 42)
    return [[start, start + 1, start + 2] for start in starts]


def matrix_rows(spans: list[str], strand: str) -> list[tuple[str, str, int]]:
    reference = REFERENCES[strand][13:58]
    codes = [
        [0 if base == reference[i] else BASES.index(base) + 1
         for i, base in enumerate(span[13:58])]
        for span in spans
    ]
    n = len(codes)
    wrong = [[value > 0 for value in row] for row in codes]
    errors_per_read = [sum(row) for row in wrong]
    rows: list[tuple[str, str, int]] = [("reads", "all", n)]

    def add(table: str, key: str | int, value: int) -> None:
        if value:
            rows.append((table, str(key), value))

    for j in range(45):
        add("position_errors", j + 1, sum(row[j] for row in wrong))

    for j in range(45):
        for b, base in enumerate(BASES):
            if base != reference[j]:
                add("substitution", f"{j + 1}:{reference[j]}>{base}",
                    sum(row[j] == b + 1 for row in codes))

    for name, predicate in (
        ("0", lambda x: x == 0),
        ("1", lambda x: x == 1),
        ("2", lambda x: x == 2),
        ("3+", lambda x: x >= 3),
    ):
        add("errors_per_read", name, sum(predicate(k) for k in errors_per_read))

    for triplet, block in enumerate(triplet_blocks(strand), 1):
        block_counts = [sum(wrong_read[j] for j in block) for wrong_read in wrong]
        for k in range(4):
            add("triplet_errors", f"{triplet}:{k}", sum(value == k for value in block_counts))

    if strand == "plus":
        for k in range(7):
            add("hexamer_errors", k,
                sum(sum(read[21:27]) == k for read in wrong))

    for group, predicate in (
        ("1", lambda x: x == 1),
        ("2", lambda x: x == 2),
        ("3+", lambda x: x >= 3),
    ):
        haplotypes = Counter(
            tuple((j, codes[i][j]) for j in range(45) if codes[i][j] > 0)
            for i, k in enumerate(errors_per_read)
            if predicate(k)
        )
        sizes = list(haplotypes.values())
        multiplicities = Counter(sizes)
        add("haplotype", f"{group}:distinct", len(sizes))
        add("haplotype", f"{group}:largest", max(sizes, default=0))
        add("haplotype", f"{group}:reads_in_repeated",
            sum(size for size in sizes if size >= 2))
        for multiplicity, count in sorted(multiplicities.items()):
            add("haplotype_multiplicity", f"{group}:{multiplicity}", count)

    return rows


def generate(input_path: Path, output_path: Path) -> tuple[int, str]:
    with input_path.open(encoding="utf-8", newline="") as stream:
        reads = list(csv.DictReader(stream, delimiter="\t"))
    if len(reads) != 62:
        raise ValueError(f"expected 62 records; found {len(reads)}")
    if Counter(row["strand"] for row in reads) != {"minus": 31, "plus": 31}:
        raise ValueError("expected 31 minus and 31 plus reads")

    annotated = [
        {**row, "membership": classify(row["read"], row["strand"])}
        for row in reads
    ]

    counts = {}
    output_rows = []
    for set_name in MATRIX_SETS:
        for strand in ("minus", "plus"):
            selected = []
            for row in annotated:
                if row["strand"] != strand:
                    continue
                membership = row["membership"]
                include = {
                    "S0-direct": membership["s0_direct"],
                    "S0-direct-norepeat": membership["s0_direct_norepeat"],
                    "S0-model": membership["s0_model"],
                    "S1": membership["s1"],
                }[set_name]
                if include:
                    span = membership["s1_span"] if set_name == "S1" else membership["d2_span"]
                    if span is None or len(span) != 74:
                        raise AssertionError(f"{row['id']} entered {set_name} without a 74-nt span")
                    selected.append(span)

            counts.setdefault(strand, {})[set_name] = len(selected)
            for table, key, value in matrix_rows(selected, strand):
                output_rows.append((set_name, strand, table, key, value))

    with output_path.open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("set", "strand", "table", "key", "value"))
        writer.writerows(output_rows)

    digest = hashlib.sha256(output_path.read_bytes()).hexdigest()
    for strand in ("minus", "plus"):
        print(strand, counts[strand])
    print(f"rows={len(output_rows)}")
    print(f"sha256={digest}")
    return len(output_rows), digest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.input, args.output)


if __name__ == "__main__":
    main()
