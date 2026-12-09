"""Check a candidate QT45 sequence against the base pairs named in the paper's TEXT.

Why this exists: round 4 (GPT) reconstructed a 45-nt (+) sequence from the block order read off
Fig. 4C/4D (an image). Checking that the 13 triplets + hexamer tile that sequence is circular, because
the sequence was built from the blocks. This module tests it against an INDEPENDENT source: the
base pairs that the text of Gianni et al. 2026 (Science 391:1022; PMC7618777) names for the QT45
ribozyme: "canonical base pairs (G10-C36, U16-A34, G18-C30, C8-G39, G7-C40, G6-C41) and
non-canonical pairing (C11-U35)".

LIMITS (read before using the result):
  * The text does not state the numbering convention (5'->3' on the ribozyme strand is assumed).
    So the check scans simple alternatives (reversed, complemented, reverse-complemented, shifts of
    up to +-10) and compares the best of them with a composition-preserving shuffle null.
  * The text gives only these 14 nucleotide identities (7 pairs). It cannot reconstruct the
    sequence; it can only contradict a candidate.
  * A candidate that matches few of the 14 identities under every alignment is NOT shown wrong in
    every convention; it is shown unsupported by the text, which is what an unverified figure reading
    needs to be told.
"""
import random

# nucleotide identities implied by the named pairs: position -> base
PAPER_CONSTRAINTS = {6: "G", 41: "C", 7: "G", 40: "C", 8: "C", 39: "G", 10: "G", 36: "C",
                     11: "C", 35: "U", 16: "U", 34: "A", 18: "G", 30: "C"}
PAPER_PAIRS = [(10, 36), (16, 34), (18, 30), (8, 39), (7, 40), (6, 41), (11, 35)]
_COMP = {"A": "U", "U": "A", "G": "C", "C": "G"}


def revcomp(s):
    return "".join(_COMP[c] for c in reversed(s))


TRANSFORMS = {
    "id": lambda s: s,
    "reverse": lambda s: s[::-1],
    "complement": lambda s: "".join(_COMP[c] for c in s),
    "revcomp": revcomp,
}


def identity_matches(seq, transform="id", offset=0):
    """Number of the 14 paper-stated identities reproduced when position p of the paper maps to
    position p+offset (1-based) of transform(seq)."""
    s = TRANSFORMS[transform](seq)
    n = 0
    for p, base in PAPER_CONSTRAINTS.items():
        k = p + offset - 1
        if 0 <= k < len(s) and s[k] == base:
            n += 1
    return n


def best_alignment(seq, max_shift=10):
    """(matches, transform, offset) maximising identity matches over 4 transforms x 2*max_shift+1 shifts."""
    best = (-1, None, None)
    for tn in TRANSFORMS:
        for off in range(-max_shift, max_shift + 1):
            m = identity_matches(seq, tn, off)
            if m > best[0]:
                best = (m, tn, off)
    return best


def shuffle_null(seq, n=1000, seed=0, max_shift=10):
    """Best-alignment score of n composition-preserving shuffles of seq (the chance level)."""
    rng = random.Random(seed)
    letters = list(seq)
    out = []
    for _ in range(n):
        rng.shuffle(letters)
        out.append(best_alignment("".join(letters), max_shift)[0])
    return out


# The text also says hexamers bind "the template region for the AU-rich apical loop (G25-C30, or
# A22-U27)": the first and last base of each 6-nt site on the template strand (strand not stated).
PAPER_SITES = {(22, 27): ("A", "U"), (25, 30): ("G", "C")}


def site_report(seq):
    """For each named hexamer site, does the (+) strand or its reverse complement (-) have the
    stated first and last base at those positions?"""
    out = {}
    for name, s in (("(+)", seq), ("(-)", revcomp(seq))):
        out[name] = {f"{a}-{b}": (s[a - 1], s[b - 1]) == ends for (a, b), ends in PAPER_SITES.items()}
    return out


def tiles(seq, blocks):
    """True if the concatenated blocks equal seq. Circular when seq was built from the blocks."""
    return "".join(blocks) == seq


def report(seq, n_null=1000, seed=0):
    no_shift = identity_matches(seq)
    best = best_alignment(seq)
    null = sorted(shuffle_null(seq, n_null, seed))
    q95 = null[int(0.95 * (len(null) - 1))]
    return dict(length=len(seq), no_shift_matches=no_shift, constraints=len(PAPER_CONSTRAINTS),
                best_alignment=best, null_q95=q95,
                p_best_ge=sum(1 for x in null if x >= best[0]) / len(null))


GPT_ROUND4_PLUS = "GCCCCCGAGAUCGGAAACAUUGAUGACUCGCAGGCGGCAAGGGGC"
GPT_ROUND4_BLOCKS = ["GCC", "CCC", "GAG", "AUC", "GGA", "AAC", "AUUGAU", "GAC", "UCG", "CAG", "GCG",
                     "GCA", "AGG", "GGC"]

if __name__ == "__main__":
    print(report(GPT_ROUND4_PLUS))
    print("hexamer-site end bases:", site_report(GPT_ROUND4_PLUS))
    print("tiles (circular):", tiles(GPT_ROUND4_PLUS, GPT_ROUND4_BLOCKS))
