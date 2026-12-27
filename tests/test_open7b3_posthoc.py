"""The post hoc counts of the OPEN7-B3 run do what their names say."""
from analysis import open7b3_posthoc as P


def _set(r0, e):
    return {"R0": r0, "E": e}


def _data_set(model, anchor, without_pair_e=None):
    return {"sets": {"S0-model": model, "S0-anchor": anchor}, "reads_without_pair": _set(1.0, without_pair_e)}


def test_agreement_needs_both_sets_and_an_estimable_contrast():
    results = [_data_set(_set(2.0, 1.4), _set(3.0, 1.3)), _data_set(_set(2.0, None), _set(3.0, 1.3)),
               _data_set(_set(1.2, 1.4), _set(3.0, 1.3)), _data_set(_set(2.0, 0.9), _set(3.0, 1.3))]
    assert P.agreement(results, 1.0) == 2
    assert P.agreement(results, 1.5) == 1


def test_contrast_without_pairs_counts_only_estimable_values():
    one = _set(2.0, 1.4)
    values = (None, -0.5, 1.2, 0.3)
    c = P.contrast_without_pairs([_data_set(one, one, v) for v in values])
    assert c == dict(data_sets=4, estimable=3, lowest=-0.5, highest=1.2, negative=1, above_1_15=1)


def test_null_errors_are_computed_on_the_reads_without_a_pair():
    e = P.null_errors("s005-copy-q20", "minus", 1, n=4000)
    assert 3000 < e["N"] < 3400
    assert all(e[k] > 0 for k in ("R0_null_se", "R1_null_se", "R2_null_se"))
