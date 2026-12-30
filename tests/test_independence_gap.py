"""The arithmetic behind the 6.5 % against 10.9 % comparison (ledger C-07): analysis/independence_gap.py."""
import numpy as np
import pytest

from analysis import independence_gap as G


def test_independent_errors_can_give_both_published_numbers():
    f = G.witness()
    assert G.perfect_independent(f) == pytest.approx(0.109, abs=1e-12)
    assert G.type_geometric_mean(f) == pytest.approx(0.941, abs=5e-4)
    assert G.type_geometric_mean(f) ** 45 < 0.066  # the figure that C-07 compared with 10.9 %


def test_the_same_comparison_can_point_the_other_way():
    f = G.witness(position=30, weak=0.20)
    assert G.perfect_independent(f) == pytest.approx(0.109, abs=1e-12)
    assert G.type_geometric_mean(f) ** 45 > 0.25


def test_a_plain_mean_over_positions_would_bound_the_perfect_share():
    """If the printed number were the plain mean over the 45 positions, independence could not exceed mean^45."""
    rng = np.random.default_rng(1)
    for _ in range(1000):
        f = rng.uniform(0.2, 1.0, 45)
        assert G.perfect_independent(f) <= f.mean() ** 45 * (1 + 1e-12)
