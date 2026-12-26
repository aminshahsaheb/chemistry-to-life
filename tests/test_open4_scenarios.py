"""The generators of analysis/open4_scenarios.py against the text of analysis/results/SCENARIOS_OPEN4.md, and the path
from a generated data set through steps 0, 2 and 3 (PREREG precondition 2: a synthetic test of the whole pipeline).
Synthetic reads only."""
import json
import zipfile
from collections import Counter

import numpy as np
import pytest

from analysis import open4_scenarios as O
from analysis import track_b_00_register as R
from analysis import track_b_02_sets as S
from analysis import track_b_03_report as T
from analysis.track_a_authors_filter import CORRECT, LENGTH, rc_dna
from test_track_b import expected_for

SMALL_B = dict(null=10, recurrence_primary=20, recurrence_other=10)


def spans(records):
    return [rc_dna(r) for r in records]


def test_rates_of_a_are_a_sinusoid_of_period_17_with_mean_p0():
    rate = O.rates_of_a(3.3)
    assert rate.shape == (45,) and rate.mean() == pytest.approx(0.005, rel=1e-12)
    assert np.allclose(rate[:-17], rate[17:])
    assert rate.max() / rate.min() == pytest.approx(1.3 / 0.7, rel=0.02)


@pytest.mark.parametrize("generator", O.GENERATORS)
@pytest.mark.parametrize("strand", O.STRANDS)
def test_data_are_reproducible_and_the_primer_sites_stay_as_in_the_reference(generator, strand):
    records = O.generate(generator, strand, 1, n=3000)
    assert records == O.generate(generator, strand, 1, n=3000)
    assert records != O.generate(generator, strand, 2, n=3000)
    reference = CORRECT[strand]
    lengths = Counter(len(r) for r in records)
    assert (set(lengths) == {LENGTH}) if generator != "A" else (len(lengths) > 1 and lengths[LENGTH] > 0.97 * 3000)
    for span in spans(records):
        assert span.startswith(reference[:13]) and span.endswith(reference[58:])


def test_the_seed_rule_is_the_written_one():
    import hashlib
    digest = hashlib.sha256(b"OPEN4|B|plus|7").digest()
    assert O.seed_of("B", "plus", 7) == int.from_bytes(digest[:8], "big")


def test_substitution_kinds_and_mean_rates():
    reference = CORRECT["minus"]
    n = 40_000
    for generator, mean, tolerance in (("B", 0.01, 0.06), ("C", 0.002 + 0.05 * 1.7 * (0.30 - 0.002) / 45, 0.08)):
        kinds = Counter()
        for span in spans(O.generate(generator, "minus", 3, n=n)):
            for ref, base in zip(reference[13:58], span[13:58]):
                if ref != base:
                    kinds["transition" if base == O.TRANSITION[ref] else "transversion"] += 1
        total = sum(kinds.values())
        assert total / (n * 45) == pytest.approx(mean, rel=tolerance)
        assert kinds["transition"] / total == pytest.approx(0.7, abs=0.02)


def test_damage_of_c_is_local():
    """Among reads with two errors, neighbouring places are far more frequent than for independent errors (which would
    put 2/45 of the pairs next to each other)."""
    reference = CORRECT["minus"]
    gaps = []
    for span in spans(O.generate("C", "minus", 1, n=40_000)):
        where = [j for j in range(13, 58) if span[j] != reference[j]]
        if len(where) == 2:
            gaps.append(where[1] - where[0])
    assert len(gaps) > 100 and sum(g <= 2 for g in gaps) / len(gaps) > 0.4


def test_a_run_is_kept_continued_and_failures_are_recorded(tmp_path, monkeypatch, capsys):
    O.run(tmp_path, n=300, B=SMALL_B, generators=("B",), repetitions=(1,))
    first = {p.name: p.read_bytes() for p in tmp_path.glob("B_*.json")}
    assert sorted(first) == ["B_minus_01.json", "B_plus_01.json"]
    result = json.loads(first["B_minus_01.json"])
    assert sorted(result["sets"]) == sorted(O.X.RULES) and result["sets"]["all"]["N"] == 300
    assert "recurrence" in result["sets"]["registered"] and "recurrence" not in result["sets"]["all"]

    def broken(*args, **kwargs):
        raise ValueError("planned failure")
    monkeypatch.setattr(O, "run_one", broken)
    O.run(tmp_path, n=300, B=SMALL_B, generators=("B", "C"), repetitions=(1,))
    assert {p.name: p.read_bytes() for p in tmp_path.glob("B_*.json")} == first            # nothing was redone
    assert "planned failure" in json.loads((tmp_path / "C_plus_01.json").read_text())["failed"]
    reports = sorted(p.name for p in tmp_path.glob("run_report_*.json"))
    assert reports == ["run_report_1.json", "run_report_2.json"]
    report = json.loads((tmp_path / "run_report_2.json").read_text())
    assert report["data_sets_in_this_call"] == 2 and "PCG64" in report["rng"]
    text = O.summary(tmp_path)
    assert "data sets: 4, failed: 2" in text and "| B | minus | registered |" in text and "| C |" not in text


def test_a_generated_archive_goes_through_steps_0_2_and_3(tmp_path):
    """The rules of the scenario run (analysis/selection_bias.py, its own saving computation) and the sets of the
    pipeline are the same reads with the same numbers: registered = S0-model, saving 0 = S0-anchor, saving <= 1 =
    S0-save1, all = S0-direct."""
    n = 1500
    zp = tmp_path / "scenario.zip"
    O.write_archive("A", 2, zp, n=n)
    with zipfile.ZipFile(zp) as z:
        assert len(z.namelist()) == 9
    R.register(zp, tmp_path / "reg", expect=expected_for(zp))
    S.build(zp, tmp_path / "reg", tmp_path / "sets")
    T.build(zp, tmp_path / "reg", tmp_path / "sets", tmp_path / "out", B=SMALL_B)
    files = json.loads((tmp_path / "out" / "statistics.json").read_text())["files"]
    for strand, name in (("minus", "QTminusbyQT_NNN"), ("plus", "QTplusbyQT_defhex")):
        direct = O.run_one("A", strand, 2, n=n, B=SMALL_B)
        for rule, set_name in (("registered", "S0-model"), ("saving 0", "S0-anchor"), ("saving <= 1", "S0-save1"),
                               ("all", "S0-direct")):
            piped, own = files[name]["sets"][set_name]["within_triplet"], direct["sets"][rule]["within_triplet"]
            assert piped == own, (strand, rule)
    assert all(files[name]["sets"]["S0-model"]["within_triplet"]["N"] == 0
               for name in R.SELF_FILES if name not in ("QTminusbyQT_NNN", "QTplusbyQT_defhex"))
