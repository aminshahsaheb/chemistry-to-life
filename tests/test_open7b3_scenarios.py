"""OPEN7-B3: the generator does what SCENARIOS_OPEN7B3.md says and the runner keeps what it cannot compute."""
import json

import numpy as np
import pytest

from analysis import open7b3_scenarios as B
from analysis.track_a_authors_filter import CORRECT


def test_the_registered_grid_and_seeds():
    assert len(B.ARMS) == 12 and len(B.ARMS) * len(B.STRANDS) * len(B.REPETITIONS) == 240
    assert [a.name for a in B.ARMS][:4] == ["s000-copy-q05", "s000-copy-q20", "s000-random-q05", "s000-random-q20"]
    assert B.N_READS == 50_000
    import hashlib
    text = b"OPEN7-B3|s005-copy-q20|plus|07"
    assert B.seed_of("s005-copy-q20", "plus", 7) == int.from_bytes(hashlib.sha256(text).digest()[:8], "big")


def test_blocks_leave_the_hexamer_out_and_pairs_are_never_adjacent():
    assert B.block_starts("minus") == list(range(0, 45, 3))
    assert B.block_starts("plus") == [0, 3, 6, 9, 12, 15, 18, 27, 30, 33, 36, 39, 42]
    for strand, blocks in (("minus", 15), ("plus", 13)):
        pairs = B.block_pairs(strand)
        assert len(pairs) == len(set(pairs)) == blocks * (blocks - 1) - 2 * (blocks - 1)
        assert all(abs(i - j) >= 2 for i, j in pairs)


@pytest.mark.parametrize("strand", B.STRANDS)
def test_the_move_against_a_second_way_of_writing_it(strand):
    """The second way works on tagged letters, so the receiver is found by identity and no index is adjusted."""
    window = CORRECT[strand][B.LO:B.HI]
    starts = B.block_starts(strand)
    for i, j in B.block_pairs(strand):
        tagged = list(enumerate(window))
        anchor = tagged[starts[j]]
        rest = tagged[:starts[i]] + tagged[starts[i] + 3:]
        at = rest.index(anchor)
        expected = "".join(c for _, c in rest[:at]) + "GTA" + "".join(c for _, c in rest[at:])
        assert B.move_triplet(window, starts[i], starts[j], "GTA") == expected


@pytest.mark.parametrize("arm", ("s000-copy-q20", "s000-random-q20"))
def test_without_substitutions_only_the_pair_changes_a_read(arm):
    spans, paired, apart, unchanged = B.generate(arm, "plus", 1, n=3000)
    reference = CORRECT["plus"]
    assert all(len(s) == 74 and s[:13] == reference[:13] and s[58:] == reference[58:] for s in spans)
    assert all(s == reference for s, p in zip(spans, paired) if not p)
    assert ((apart >= 2) == paired).all() and not unchanged[~paired].any()
    assert 0.17 < paired.mean() < 0.23
    if "copy" in arm:                                   # the same letters in another order
        assert all(sorted(s) == sorted(reference) for s in spans)


def test_one_small_data_set_and_its_nested_sets():
    result = B.run_one("s005-random-q20", "minus", 1, n=3000, checks=60)
    sets = result["sets"]
    assert result["reads_checked_against_step_2"] == 75
    assert sets["S0-direct"]["N"] == 3000 and sets["S0-direct"]["share_of_pair_reads"] == 1.0
    assert sets["S0-model"]["N"] <= sets["S0-anchor"]["N"] <= sets["S0-save1"]["N"] <= 3000
    # the primer sites of these reads are exact, so S1 cannot differ from S0
    assert sets["S1"] == sets["S0-model"] and sets["S1-anchor"] == sets["S0-anchor"]
    assert sets["S0-anchor"]["tied_members"] == sets["S0-anchor"]["N"] - sets["S0-model"]["N"]
    assert result["reads_without_pair"]["N"] == 3000 - result["with_pair"]


def test_a_failed_data_set_leaves_a_file_that_says_so(tmp_path, monkeypatch, capsys):
    def broken(*args, **kwargs):
        raise RuntimeError("broken on purpose")

    monkeypatch.setattr(B, "run_one", broken)
    B.run(tmp_path / "out", arms=["s000-copy-q05"], repetitions=[1], n=10)
    records = B.load(tmp_path / "out")
    assert len(records) == 2 and all("broken on purpose" in r["failed"] for r in records)
    assert "failed: 2" in B.summary(tmp_path / "out")
    capsys.readouterr()


def test_the_summary_of_a_small_run(tmp_path, capsys):
    B.run(tmp_path / "out", arms=["s000-copy-q05"], repetitions=[1], n=2000)
    text = B.summary(tmp_path / "out")
    assert "data sets: 2, failed: 0" in text and "n/e" in text      # the reads without a pair have no error at p = 0
    stored = json.loads((tmp_path / "out" / B.file_name("s000-copy-q05", "minus", 1)).read_text())
    assert np.isfinite(stored["sets"]["S0-direct"]["R0"]) and stored["reads_without_pair"]["R0"] is None
    capsys.readouterr()
