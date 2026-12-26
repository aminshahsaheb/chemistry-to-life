#!/usr/bin/env python3
"""Independent audit of OPEN-7. Standard library only; does not import the project or any of its modules."""
from itertools import combinations
from collections import defaultdict

REFS = {
    "minus": "GGGCTGCCAACCGGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCGGGTCGGCATGGCATC",
    "plus":  "GGGCTGCCAACCGGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCGGGTCGGCATGGCATC",
}
BASES = "ACGT"

def triplet_blocks(strand):
    if strand == "minus":
        return [tuple(range(i, i + 3)) for i in range(0, 45, 3)]
    return ([tuple(range(i, i + 3)) for i in range(0, 21, 3)] +
            [tuple(range(i, i + 3)) for i in range(27, 45, 3)])

def edit_distance_and_optimal_count(reference, read):
    """Levenshtein unit cost, counting every distinct optimal alignment path."""
    n, m = len(reference), len(read)
    cost = [[0] * (m + 1) for _ in range(n + 1)]
    count = [[1] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        cost[i][0], count[i][0] = i, 1
    for j in range(m + 1):
        cost[0][j], count[0][j] = j, 1
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            values = (
                cost[i - 1][j - 1] + (reference[i - 1] != read[j - 1]),
                cost[i - 1][j] + 1,
                cost[i][j - 1] + 1,
            )
            best = min(values)
            cost[i][j] = best
            count[i][j] = sum(
                paths for paths, value in zip(
                    (count[i - 1][j - 1], count[i - 1][j], count[i][j - 1]), values
                ) if value == best
            )
    return cost[n][m], count[n][m]

def evaluate(strand):
    reference = REFS[strand]
    blocks = triplet_blocks(strand)
    triplet_of = {position: block_id for block_id, block in enumerate(blocks) for position in block}
    positions = sorted(triplet_of)
    totals = defaultdict(lambda: [0, 0, 0, 0])  # [all, strict, saving0, saving<=1]
    same_triplet = [0, 0, 0, 0]
    for i, j in combinations(positions, 2):
        same = triplet_of[i] == triplet_of[j]
        distance = min(j - i, 6)
        row = totals[distance]
        for base_i in BASES:
            if base_i == reference[13 + i]:
                continue
            for base_j in BASES:
                if base_j == reference[13 + j]:
                    continue
                read = list(reference)
                read[13 + i], read[13 + j] = base_i, base_j
                read = "".join(read)
                hamming = sum(a != b for a, b in zip(reference, read))
                optimum, n_opt = edit_distance_and_optimal_count(reference, read)
                saving = hamming - optimum
                strict = (optimum == hamming and n_opt == 1)
                saving0 = (saving == 0)
                saving1 = (saving <= 1)
                flags = (1, int(strict), int(saving0), int(saving1))
                for k, flag in enumerate(flags):
                    row[k] += flag
                    if same:
                        same_triplet[k] += flag
    grand = [sum(row[k] for row in totals.values()) for k in range(4)]
    print(f"\n{strand}:")
    for distance in sorted(totals):
        row = totals[distance]
        label = "6+" if distance == 6 else str(distance)
        dropped_pct = 100 * (row[0] - row[1]) / row[0]
        print(f"  distance={label}: total={row[0]}, strict_kept={row[1]}, strict_dropped={row[0]-row[1]} ({dropped_pct:.2f}%), saving0={row[2]}, saving<=1={row[3]}")
    baseline = same_triplet[0] / grand[0]
    print(f"  totals [all, strict, saving0, saving<=1] = {grand}")
    print(f"  same-triplet pairs = {same_triplet}")
    print("  R0 = " + " / ".join(f"{(same_triplet[k]/grand[k])/baseline:.4f}" for k in range(1, 4)))

if __name__ == "__main__":
    for strand in ("minus", "plus"):
        evaluate(strand)
