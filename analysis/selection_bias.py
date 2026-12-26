"""Which reads do the gap-free read sets leave out, and what does that do to the statistic of PREREG section 5?

    python3 -I analysis/selection_bias.py > analysis/results/SELECTION_BIAS_round30.txt        # about ten minutes

S0-model and S1 keep a read only if every optimal alignment is gap-free. With unit costs two substitutions cost the
same as one deletion plus one insertion, and such ties arise mostly when the two substitutions are close, so the
rule removes exactly the pairs that section 5 counts (found in round 30, ledger C-183). Four rules are compared, by
the "saving" of a read: its mismatches position by position minus the cost of its optimal alignment.
    registered   keep if the gap-free alignment is the only optimal one (S0-model of v0.13)
    saving 0     keep unless a gapped alignment is strictly cheaper
    saving <= 1  keep unless a gapped alignment saves 2 or more
    all          keep every read of 74 nt (S0-direct)
Synthetic reads only. Every number here is about the generators written below, not about real reads.
"""
import itertools
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analysis import alignment_signature as A  # noqa: E402
from analysis import track_b_01_align as AL  # noqa: E402
from analysis import track_b_03_report as T  # noqa: E402
from analysis import within_triplet_test as W  # noqa: E402
from analysis.track_a_authors_filter import CORRECT  # noqa: E402

RULES = ("registered", "saving 0", "saving <= 1", "all")
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
TRANSVERSIONS = {"A": "CT", "G": "CT", "C": "AG", "T": "AG"}
STRANDS = ("minus", "plus")


def triplets_of(strand):
    """The triplets of the statistic as 0-based window positions; the (+) hexamer is in none of them."""
    if strand == "minus":
        return [tuple(b) for b in W.MINUS_BLOCKS]
    return [tuple(W.PLUS_COLUMNS[c] for c in b) for b in W.PLUS39_BLOCKS]


def kept(reference: str, span: str):
    """For one 74-letter span: which of the four rules keep it, in the order of RULES."""
    mismatches = sum(a != b for a, b in zip(reference, span))
    if mismatches <= 1:                          # one optimum, the gap-free one
        return True, True, True, True
    saving = mismatches - A.optimum(reference, span)[0]
    return AL.align(reference, span).gap_free, saving <= 0, saving <= 1, True


def substituted(reference, changes):
    """`changes`: {window position (0-based): base}."""
    read = list(reference)
    for j, base in changes.items():
        read[13 + j] = base
    return "".join(read)


def others(reference, j):
    return [b for b in "ACGT" if b != reference[13 + j]]


def exact_two(strand, distances=None):
    """Every read with exactly two substitutions in the triplet positions. Returns
    {(same triplet, distance capped at 6): [reads, kept by each rule]}."""
    reference, blocks = CORRECT[strand], triplets_of(strand)
    triplet = {j: t for t, b in enumerate(blocks) for j in b}
    out = {}
    for i, j in itertools.combinations(sorted(triplet), 2):
        if distances is not None and j - i not in distances:
            continue
        row = out.setdefault((triplet[i] == triplet[j], min(j - i, 6)), [0] * (1 + len(RULES)))
        for a in others(reference, i):
            for b in others(reference, j):
                row[0] += 1
                for n, keep in enumerate(kept(reference, substituted(reference, {i: a, j: b})), 1):
                    row[n] += keep
    return out


def exact_whole_triplet(strand):
    """Every read whose only errors are all three positions of one triplet: [reads, kept by each rule]."""
    reference = CORRECT[strand]
    row = [0] * (1 + len(RULES))
    for block in triplets_of(strand):
        for bases in itertools.product(*(others(reference, j) for j in block)):
            row[0] += 1
            for n, keep in enumerate(kept(reference, substituted(reference, dict(zip(block, bases)))), 1):
                row[n] += keep
    return row


def simulate(job):
    """Independent substitutions (rate p), Poisson(indels) one-base insertions or deletions per read and, for a
    share `planted` of the reads, one whole triplet substituted on top. Reads that are not 74 nt long are in no set.
    Returns the job and, per rule, (reads, R0, R1, R2)."""
    strand, p, indels, planted, n, seed = job
    rng = np.random.default_rng(seed)
    reference, blocks = CORRECT[strand], triplets_of(strand)
    sets = [[] for _ in RULES]
    for _ in range(n):
        hit = set(np.flatnonzero(rng.random(45) < p).tolist())
        if planted and rng.random() < planted:
            hit |= set(blocks[rng.integers(len(blocks))])
        window = list(reference[13:58])
        for j in sorted(hit):
            base, x = reference[13 + j], rng.random()
            window[j] = TRANSITION[base] if x < 0.7 else TRANSVERSIONS[base][int(x >= 0.85)]
        for _ in range(rng.poisson(indels) if indels else 0):
            if rng.random() < 0.5:
                window.insert(int(rng.integers(0, len(window) + 1)), "ACGT"[rng.integers(4)])
            elif window:
                del window[int(rng.integers(0, len(window)))]
        if len(window) != 45:
            continue
        span = reference[:13] + "".join(window) + reference[58:]
        for chosen, keep in zip(sets, kept(reference, span)):
            if keep:
                chosen.append(span)
    result = []
    for chosen in sets:
        ratios = T.frame_ratios(T.error_codes("".join(chosen).encode(), strand), strand)
        result.append((len(chosen), ratios["R0"], ratios["R1"], ratios["R2"]))
    return job, result


# (error rate, indels per read, share of reads with a planted triplet, reads, seed)
SETTINGS = ((0.005, 0.0, 0.0, 100_000, 1), (0.02, 0.0, 0.0, 60_000, 2), (0.06, 0.0, 0.0, 30_000, 3),
            (0.02, 0.05, 0.0, 60_000, 4), (0.02, 0.20, 0.0, 60_000, 5), (0.02, 0.0, 0.02, 60_000, 6))


def main(jobs=2):
    print("Selection by the gap-free rules (PREREG section 3). Synthetic reads; rules: " + ", ".join(RULES) + ".")
    print("\n1. Exact: every read with exactly two substitutions in the triplet positions. Share kept by each rule.")
    for strand in STRANDS:
        table = exact_two(strand)
        total = [sum(row[n] for row in table.values()) for n in range(1 + len(RULES))]
        same = [sum(row[n] for (s, _), row in table.items() if s) for n in range(1 + len(RULES))]
        for distance in range(1, 7):
            row = [sum(r[n] for (_, d), r in table.items() if d == distance) for n in range(1 + len(RULES))]
            label = f"{distance}" if distance < 6 else "6 or more"
            print(f"  ({strand}) distance {label}: {row[0]} reads, kept " +
                  " / ".join(f"{row[n] / row[0]:.4f}" for n in range(1, 1 + len(RULES))))
        print(f"  ({strand}) expected R0 of reads with two errors, independent and uniform (1 is unbiased): " +
              " / ".join(f"{(same[n] / total[n]) / (same[0] / total[0]):.4f}" for n in range(1, 1 + len(RULES))))
    print("\n2. Exact: every read with one whole triplet substituted and nothing else. Share kept by each rule.")
    for strand in STRANDS:
        row = exact_whole_triplet(strand)
        print(f"  ({strand}) {row[0]} reads, kept " + " / ".join(f"{row[n] / row[0]:.4f}" for n in range(1, 1 + len(RULES))))
    print("\n3. Simulated: R0 / R1 / R2 and the number of reads in each set.")
    todo = [(strand, *setting[:3], setting[3], 10 * setting[4] + k) for setting in SETTINGS
            for k, strand in enumerate(STRANDS)]
    with ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("spawn")) as pool:
        for (strand, p, indels, planted, n, seed), result in pool.map(simulate, todo):
            print(f"  ({strand}) error rate {p}, indels per read {indels}, planted triplet in {planted} of reads, "
                  f"{n} reads, seed {seed}")
            for rule, (size, r0, r1, r2) in zip(RULES, result):
                print(f"      {rule:<12} N = {size:6d}   {r0:.3f} / {r1:.3f} / {r2:.3f}")
            sys.stdout.flush()


if __name__ == "__main__":
    main()
