"""The exact parts of analysis/selection_bias.py (round 30, ledger C-183, C-184): which reads each gap-free rule keeps."""
import pytest

from analysis import selection_bias as B
from analysis.track_a_authors_filter import CORRECT


@pytest.mark.parametrize("strand, adjacent, registered_adjacent, whole, registered_whole, saving0_whole",
                         [("minus", 396, 231, 405, 150, 354), ("plus", 333, 198, 351, 123, 311)])
def test_exact_counts(strand, adjacent, registered_adjacent, whole, registered_whole, saving0_whole):
    table = B.exact_two(strand, distances={1})
    totals = [sum(row[n] for row in table.values()) for n in range(5)]
    assert totals == [adjacent, registered_adjacent, adjacent, adjacent, adjacent]
    assert B.exact_whole_triplet(strand) == [whole, registered_whole, saving0_whole, whole, whole]


def test_one_adjacent_pair_that_the_registered_rule_drops_and_the_others_keep():
    """Two substitutions that read like the reference shifted by one place: two mismatches, or one base deleted and one
    inserted, at the same cost of 2."""
    reference = CORRECT["minus"]
    i = 20
    assert reference[i] != reference[i + 1] != reference[i + 2]
    span = reference[:i] + reference[i + 1] + reference[i + 2] + reference[i + 2:]
    assert sum(a != b for a, b in zip(reference, span)) == 2
    assert B.kept(reference, span) == (False, True, True, True)
    assert B.kept(reference, reference) == (True, True, True, True)
