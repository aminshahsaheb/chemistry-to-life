"""The adversarial generators of analysis/open7_scenarios.py against the text of analysis/results/SCENARIOS_OPEN7.md,
and its batched alignment against the pipeline's aligner and against a plain one. Synthetic reads only."""
import hashlib
import json
import random
from collections import Counter

import numpy as np
import pytest

from analysis import alignment_signature as A
from analysis import open7_scenarios as O
from analysis import selection_bias as X
from analysis.track_a_authors_filter import CORRECT, LENGTH, authors_filter, rc_dna


def test_the_twelve_arms_and_the_seed_rule():
    assert [a.name for a in O.ARMS] == [
        "H-p05", "H-p20", "L3-p05", "L3-p20", "M-s005-H-p05", "M-s005-H-p20", "M-s005-L3-p05", "M-s005-L3-p20",
        "M-s020-H-p05", "M-s020-H-p20", "M-s020-L3-p05", "M-s020-L3-p20"]
    digest = hashlib.sha256(b"OPEN7|L3-p20|plus|4").digest()
    assert O.seed_of("L3-p20", "plus", 4) == int.from_bytes(digest[:8], "big")


def test_homopolymer_runs():
    assert O.homopolymer_runs("AAGTTTCGG") == [(0, 2), (3, 3), (7, 2)]
    assert O.homopolymer_runs("ACGT") == []


@pytest.mark.parametrize("strand", O.STRANDS)
def test_pairs_keep_the_length_and_the_primer_sites(strand):
    reference = CORRECT[strand]
    for arm in ("H-p20", "L3-p20"):
        spans, paired = O.generate(arm, strand, 1, n=4000)
        assert spans == O.generate(arm, strand, 1, n=4000)[0]
        assert spans != O.generate(arm, strand, 2, n=4000)[0]
        assert paired.mean() == pytest.approx(0.20, abs=0.02)
        for span, has in zip(spans, paired):
            assert len(span) == LENGTH and span[:13] == reference[:13] and span[58:] == reference[58:]
            assert (span == reference) != has                       # a pair always changes the read; nothing else does
            assert authors_filter(rc_dna(span)) == span             # the authors' filter would extract exactly this


def test_h_moves_a_piece_of_a_run_and_l3_three_letters():
    """H inserts what it deleted, so the letters of the window are unchanged as a multiset; so does L3 in the half of
    its cases where the block is the same."""
    reference = CORRECT["minus"]
    spans, paired = O.generate("H-p20", "minus", 3, n=3000)
    assert all(Counter(s) == Counter(reference) for s in spans)
    spans, paired = O.generate("L3-p20", "minus", 3, n=6000)
    same = [Counter(s) == Counter(reference) for s, has in zip(spans, paired) if has]
    assert 0.45 < sum(same) / len(same) < 0.62        # half by construction, plus random blocks that happen to match
    for span, has in zip(spans[:400], paired[:400]):
        if has:
            assert A.optimum(reference, span)[0] <= 6   # three deletions and three insertions at most


def test_substitutions_of_m_have_the_written_rate_and_spectrum():
    reference = CORRECT["minus"]
    spans, paired = O.generate("M-s020-H-p05", "minus", 1, n=20000)
    kinds = Counter()
    for span, has in zip(spans, paired):
        if not has:
            for ref, base in zip(reference[13:58], span[13:58]):
                if ref != base:
                    kinds["transition" if base == O.TRANSITION[ref] else "transversion"] += 1
    total = sum(kinds.values())
    assert total / ((~paired).sum() * 45) == pytest.approx(0.02, rel=0.03)
    assert kinds["transition"] / total == pytest.approx(0.7, abs=0.01)


def test_batched_alignment_equals_a_plain_one():
    rng = random.Random(31)
    for trial in range(40):
        length = rng.randrange(1, 9)
        reference = "".join(rng.choice("ACGT") for _ in range(length))
        reads = ["".join(rng.choice("ACGT"[:2 + trial % 3]) for _ in range(length)) for _ in range(25)]
        spans = np.frombuffer("".join(reads).encode(), dtype=np.uint8).reshape(len(reads), length)
        cost, several = O.alignment_costs(spans, np.frombuffer(reference.encode(), dtype=np.uint8))
        for read, c, many in zip(reads, cost.tolist(), several.tolist()):
            want_cost, want_count = A.optimum(reference, read)
            assert (c, many) == (want_cost, want_count > 1), (reference, read)


@pytest.mark.parametrize("arm", ["H-p20", "M-s020-L3-p20"])
def test_the_rules_equal_those_of_the_pipeline_aligner(arm):
    spans, _ = O.generate(arm, "plus", 1, n=1500)
    flags, tied, hard, codes = O.apply_rules(spans, "plus")
    assert codes.shape == (1500, 45) and len(hard) > 100
    for i in range(1500):
        assert tuple(bool(flags[r][i]) for r in X.RULES) == tuple(bool(v) for v in X.kept(CORRECT["plus"], spans[i]))
    assert not (tied & flags["registered"]).any() and (tied <= flags["saving 0"]).all()
    assert O.spot_check(spans, "plus", flags, hard, 50, np.random.default_rng(0)) == 50
    flags["saving 0"][hard[0]] = not flags["saving 0"][hard[0]]
    with pytest.raises(AssertionError, match="disagree"):
        O.spot_check(spans, "plus", flags, hard, len(hard), np.random.default_rng(0))


def test_a_run_is_kept_and_summarised(tmp_path, monkeypatch):
    O.run(tmp_path, n=800, arms=["L3-p20"], repetitions=(1,))
    first = {p.name: p.read_bytes() for p in tmp_path.glob("L3-*.json")}
    assert sorted(first) == ["L3-p20_minus_01.json", "L3-p20_plus_01.json"]
    result = json.loads(first["L3-p20_minus_01.json"])
    assert result["reads"] == 800 and result["rules"]["all"]["N"] == 800
    assert result["rules"]["all"]["with_pair"] == result["with_pair"]
    assert result["truth"]["N"] == 800 - result["with_pair"]

    def broken(*args, **kwargs):
        raise ValueError("planned failure")
    monkeypatch.setattr(O, "run_one", broken)
    O.run(tmp_path, n=800, arms=["L3-p20", "H-p05"], repetitions=(1,))
    assert {p.name: p.read_bytes() for p in tmp_path.glob("L3-*.json")} == first
    text = O.summary(tmp_path)
    assert "data sets: 4, failed: 2" in text and "| L3-p20 | minus |" in text and "| H-p05 |" not in text
