"""Hold-out vectors for a second implementation of ALIGNMENT_SPEC.md (round 28): neither side chooses them.

    python3 -m analysis.alignment_holdout OTHER_PROGRAM OUTDIR [--n 400]

The seed is the sha256 of the other analyst's program file: the vectors are fixed by that file, so they cannot be
picked before it exists or adjusted after it arrives. This generator is in the repository before any such file.
Writes holdout_vectors.tsv (inputs under the contract of specification section 1), holdout_reference_output.tsv
(section 7), holdout_boundary_output.tsv (section 9) and holdout_seed.txt. OTHER_PROGRAM is only read as bytes;
it is never imported or run here. Synthetic reads only.
"""
import argparse
import hashlib
import random
from pathlib import Path

from analysis import alignment_signature as A
from analysis.track_a_authors_filter import CORRECT

BASES = "ACGT"


def vectors(seed_hex: str, n: int = 400):
    """(id, reference, read) triples fixed by the seed: edited real references (anywhere, at the window ends and inside
    runs of one base) and short strings with many optimal alignments."""
    rng = random.Random(int(seed_hex, 16))

    def edit(s, place=None):
        kind = rng.choice(("sub", "ins", "del"))
        i = rng.randrange(len(s)) if place is None else min(max(place, 0), len(s) - 1)
        if kind == "sub":
            return s[:i] + rng.choice([b for b in BASES if b != s[i]]) + s[i + 1:]
        return s[:i] + rng.choice(BASES) + s[i:] if kind == "ins" else s[:i] + s[i + 1:]

    def text(alphabet, length):
        return "".join(rng.choice(alphabet) for _ in range(length))

    out = []
    for k in range(n):
        family = k % 5
        ref = CORRECT[rng.choice(sorted(CORRECT))]
        if family == 0:                                                   # one to four edits anywhere
            read = ref
            for _ in range(rng.randint(1, 4)):
                read = edit(read)
        elif family == 1:                                                 # edits at the window ends
            read = ref
            for _ in range(rng.randint(1, 3)):
                read = edit(read, rng.choice(A.WINDOW) + rng.randint(-3, 3))
        elif family == 2:                                                 # one or two bases more or fewer inside a run
            runs = [i for i in range(len(ref) - 1) if ref[i] == ref[i + 1]]
            i, size = rng.choice(runs), rng.randint(1, 2)
            read = ref[:i] + ref[i + size:] if rng.random() < 0.5 else ref[:i] + ref[i] * size + ref[i:]
            if rng.random() < 0.5:
                read = edit(read, i + rng.randint(-4, 4))
        else:                                                             # short strings, many optima
            alphabet = "AC" if family == 3 else BASES
            ref = text(alphabet, rng.randint(3, 14))
            read = text(alphabet, max(1, len(ref) + rng.randint(-4, 5)))
        out.append((f"h-{k:03d}", ref, read))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("other_program", help="the second analyst's program file; only its bytes are used")
    ap.add_argument("outdir")
    ap.add_argument("--n", type=int, default=400)
    a = ap.parse_args(argv)
    seed = hashlib.sha256(Path(a.other_program).read_bytes()).hexdigest()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    vec = vectors(seed, a.n)
    files = {"holdout_vectors.tsv": "id\treference\tread\n" + "".join(f"{i}\t{r}\t{q}\n" for i, r, q in vec),
             "holdout_reference_output.tsv": A.run_vectors(vec),
             "holdout_boundary_output.tsv": A.run_boundary(vec),
             "holdout_seed.txt": seed + "\n"}
    for name, content in files.items():
        with open(out / name, "x", encoding="utf-8", newline="") as fh:     # an existing result is never overwritten
            fh.write(content)
        print(name, hashlib.sha256(content.encode()).hexdigest())


if __name__ == "__main__":
    main()
