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


def scan_windows(seq, L=45, n_null=1000, seed=0):
    """Real references (round 11) are 74 nt: the 45-nt ribozyme sits between constant flanks. Scan every
    L-nt window of both strands and count how many of the PAPER_CONSTRAINTS identities each reproduces
    at natural numbering INSIDE the window; compare the best window with the best window of
    composition-preserving shuffles of the whole sequence.
    Returns dict(best=(score, strand, offset), window, runner_up, null_q95, p_null, p_mc, n_null, n_windows).
    Report p_mc = (1 + k) / (n_null + 1), k = shuffles at least as good as the best window: it is never 0
    and says 'fewer than 1 in n_null+1'. p_null is the raw share, 0.0 when no shuffle reaches the score,
    and must not be quoted as a probability of zero (GPT, round 12)."""
    def windows(s):
        for strand, t in (("as given", s), ("revcomp", revcomp(s))):
            for o in range(0, len(t) - L + 1):
                yield strand, o, t[o:o + L]

    def score(w):
        return sum(1 for p, b in PAPER_CONSTRAINTS.items() if w[p - 1] == b)

    rows = sorted(((score(w), strand, o, w) for strand, o, w in windows(seq)), key=lambda r: (-r[0], r[1], r[2]))
    rng = random.Random(seed)
    best_null = []
    for _ in range(n_null):
        l = list(seq)
        rng.shuffle(l)
        best_null.append(max(score(w) for _, _, w in windows("".join(l))))
    best_null.sort()
    b = rows[0]
    return dict(best=(b[0], b[1], b[2]), window=b[3], runner_up=rows[1][0] if len(rows) > 1 else None,
                null_q95=best_null[int(0.95 * (len(best_null) - 1))],
                p_null=sum(1 for x in best_null if x >= b[0]) / n_null,
                p_mc=(1 + sum(1 for x in best_null if x >= b[0])) / (n_null + 1), n_null=n_null, n_windows=len(rows),
                constraints=len(PAPER_CONSTRAINTS))


def tile_window(window, hexamer="AUUGAU", hexamer_start=22):
    """Triplets of a 45-nt window if the hexamer sits at 1-based positions hexamer_start..+5: the
    triplets before it, the hexamer, the triplets after it. Returns None if the hexamer is not there."""
    h0 = hexamer_start - 1
    if window[h0:h0 + 6] != hexamer or h0 % 3 or (len(window) - h0 - 6) % 3:
        return None
    before = [window[i:i + 3] for i in range(0, h0, 3)]
    after = [window[i:i + 3] for i in range(h0 + 6, len(window), 3)]
    return before, window[h0:h0 + 6], after


GPT_ROUND4_PLUS = "GCCCCCGAGAUCGGAAACAUUGAUGACUCGCAGGCGGCAAGGGGC"
GPT_ROUND4_BLOCKS = ["GCC", "CCC", "GAG", "AUC", "GGA", "AAC", "AUUGAU", "GAC", "UCG", "CAG", "GCG",
                     "GCA", "AGG", "GGC"]

if __name__ == "__main__":
    print(report(GPT_ROUND4_PLUS))
    print("hexamer-site end bases:", site_report(GPT_ROUND4_PLUS))
    print("tiles (circular):", tiles(GPT_ROUND4_PLUS, GPT_ROUND4_BLOCKS))
