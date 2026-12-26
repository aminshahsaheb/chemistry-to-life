"""Track B, step 1 of the read pipeline (PREREG section 8): the aligner of one extracted span against one reference.

Kept apart from the set builders (track_b_02), which read its result and never repeat its rules. The alignment
definitions are those of analysis/alignment_signature.py (specification analysis/results/ALIGNMENT_SPEC.md, compared
with two other implementations on the committed vectors). Nothing here reads a file.
"""
import sys
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple, Optional

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analysis import alignment_signature as A  # noqa: E402

LIMIT = 64


class Alignment(NamedTuple):
    n_opt: int                    # exact number of optimal alignments, never cut off
    overflow: bool                # more than LIMIT of them; nothing below is then known
    gap_free: bool                # every optimal alignment is free of insertions and deletions (S0-model, S1)
    one_class: bool               # all optimal alignments form one gap-shift class (S2)
    one_class_nomerge: bool       # the same without merge moves (sensitivity)
    saving: Optional[int]         # mismatches position by position minus the optimal cost; None if the lengths differ.
                                  # Known also with overflow. 0: no alignment is cheaper than position by position


@lru_cache(maxsize=1 << 19)
def align(reference: str, span: str) -> Alignment:
    """`span` must already be in the orientation of `reference` and hold only A, C, G, T."""
    if not span or span.translate(str.maketrans("", "", "ACGT")):
        raise ValueError("the aligner takes a non-empty string of A, C, G and T")
    # Two strings of one length that differ in at most one place have one optimal alignment, the gap-free one:
    # any alignment with a gap needs at least one I and one D and so costs 2 or more.
    same_length = len(span) == len(reference)
    mismatches = sum(a != b for a, b in zip(reference, span)) if same_length else None
    if same_length and mismatches <= 1:
        return Alignment(1, False, True, True, True, 0)
    cost, n_opt = A.optimum(reference, span)
    saving = mismatches - cost if same_length else None
    if n_opt > LIMIT:
        return Alignment(n_opt, True, False, False, False, saving)
    # the diagonal alignment is the only gap-free one, so "every optimum is gap-free" means: there is one optimum,
    # and it is the diagonal
    gap_free = n_opt == 1 and saving == 0
    if n_opt == 1:
        return Alignment(1, False, gap_free, True, True, saving)
    optima = A.optimal_alignments(reference, span)
    return Alignment(n_opt, False, gap_free, len(A.shift_classes(reference, span, optima)) == 1,
                     len(A.shift_classes(reference, span, optima, merge=False)) == 1, saving)
