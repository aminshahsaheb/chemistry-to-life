"""Track B pipeline, step 3 (PREREG sections 4 to 7 and 9): tables, statistics and report, on synthetic reads only."""
import csv
import json
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from analysis import track_b_00_register as R
from analysis import track_b_02_sets as S
from analysis import track_b_03_report as T
from analysis import within_triplet_test as W
from analysis.track_a_authors_filter import CORRECT, LEFT, RIGHT, rc_dna
from test_track_b import BASE, build, expected_for
from test_track_b_sets import archive_of, random_records

ROOT = Path(__file__).resolve().parents[1]
GPT = ROOT / "rounds/raw/round29_gpt_files"
SMALL_B = dict(null=10, recurrence_primary=20, recurrence_other=10)
FORBIDDEN = ("clustering supported", "clustering confirmed", "clustering beyond heterogeneity", "direct dependence",
             "triplet-frame signature", "PCR duplicates detected", "molecule-level evidence")


def pipeline(tmp_path, records, **report_options):
    """Steps 0, 2 and 3 on a synthetic archive made of (strand, record) pairs; returns the output folder of step 3."""
    zp = archive_of(tmp_path / "a.zip", records)
    R.register(zp, tmp_path / "reg", expect=expected_for(zp))
    S.build(zp, tmp_path / "reg", tmp_path / "sets")
    T.build(zp, tmp_path / "reg", tmp_path / "sets", tmp_path / "out", **report_options)
    return zp, tmp_path / "out"


def tables(out):
    with open(out / "tables.tsv", encoding="ascii") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def codes_of(reads, strand):
    return T.error_codes("".join(reads).encode(), strand)


def substituted(strand, *changes):
    """The reference with the bases at the given window positions (1 to 45) replaced."""
    read = list(CORRECT[strand])
    for position in changes:
        i = 13 + position - 1
        read[i] = "ACGT"[("ACGT".index(read[i]) + 1) % 4]
    return "".join(read)


def test_tables_reproduce_the_expected_answers_of_the_second_analyst(tmp_path):
    """62 records and their expected tables, written by GPT (round 29) from the text of the PREREG without running the
    repository's scripts. NOT a blind test: the answers reached Claude before step 3 was written (ledger X-66)."""
    with open(GPT / "round29_track_b03_synthetic_reads.tsv", encoding="utf-8") as fh:
        rows = [(r["strand"], r["read"] or "") for r in csv.DictReader(fh, delimiter="\t")]
    assert len(rows) == 62 and Counter(s for s, _ in rows) == {"minus": 31, "plus": 31}
    with open(GPT / "round29_track_b03_expected_answers.tsv", encoding="utf-8") as fh:
        answers = list(csv.DictReader(fh, delimiter="\t"))
    want = {(r["strand"], r["set"], r["table"], r["key"]): int(r["value"]) for r in answers}
    assert len(want) == len(answers) == 762
    _, out = pipeline(tmp_path, rows, tables_only=True)
    shared = {(r["set"], r["table"]) for r in answers}
    mine = tables(out)
    for name in R.SELF_FILES:
        strand = "plus" if "plus" in name else "minus"
        got = {(r["strand"], r["set"], r["table"], r["key"]): int(r["value"]) for r in mine
               if r["file"] == name and (r["set"], r["table"]) in shared}
        assert got == {k: v for k, v in want.items() if k[0] == strand}, name
    assert sorted(p.name for p in out.iterdir()) == ["report.md", "run_report.json", "tables.tsv"]
    assert "Tables only" in (out / "report.md").read_text(encoding="utf-8")


def test_tables_keep_agreeing_with_the_seven_sets_of_the_second_analyst(tmp_path):
    """The 62 records of round 30 and GPT's round-32 rows for the seven positional sets, the anchored ones included,
    written from the text of PREREG v0.15. NOT a blind test (ledger X-70); it keeps the code from drifting away."""
    raw = ROOT / "rounds/raw"
    with open(raw / "round30_gpt_files/round30_track_b03_synthetic_reads.tsv", encoding="utf-8") as fh:
        rows = [(r["strand"], r["read"] or "") for r in csv.DictReader(fh, delimiter="\t")]
    with open(raw / "round32_gpt_files/round32_round30_expected_table_7sets.tsv", encoding="utf-8") as fh:
        answers = list(csv.DictReader(fh, delimiter="\t"))
    want = {(r["strand"], r["set"], r["table"], r["key"]): r["value"] for r in answers}
    assert len(rows) == 62 and len(want) == len(answers) == 1205
    sets, names = {r["set"] for r in answers}, {r["table"] for r in answers}
    assert len(sets) == 7
    _, out = pipeline(tmp_path, rows, tables_only=True)
    mine = tables(out)
    for name in R.SELF_FILES:
        strand = "plus" if "plus" in name else "minus"
        got = {(r["strand"], r["set"], r["table"], r["key"]): r["value"] for r in mine
               if r["file"] == name and r["set"] in sets and r["table"] in names}
        assert got == {k: v for k, v in want.items() if k[0] == strand}, name


@pytest.mark.parametrize("strand", ["minus", "plus"])
def test_matrix_tables_against_a_count_written_letter_by_letter(strand):
    rng = random.Random(30)
    reads = []
    for _ in range(400):
        errors = rng.sample(range(1, 46), rng.choice((0, 0, 1, 1, 2, 3, 5)))
        reads.append(substituted(strand, *errors) if rng.random() < 0.8 else reads[-1] if reads else CORRECT[strand])
    reference = CORRECT[strand][13:58]
    triplets = ([range(i, i + 3) for i in range(0, 45, 3)] if strand == "minus" else
                [range(i, i + 3) for i in (0, 3, 6, 9, 12, 15, 18, 27, 30, 33, 36, 39, 42)])
    want, haplotypes = Counter(), []
    for read in reads:
        window = read[13:58]
        wrong = [i for i in range(45) if window[i] != reference[i]]
        want["reads", "all"] += 1
        want["errors_per_read", str(len(wrong)) if len(wrong) < 3 else "3+"] += 1
        for i in wrong:
            want["position_errors", str(i + 1)] += 1
            want["substitution", f"{i + 1}:{reference[i]}>{window[i]}"] += 1
        for t, block in enumerate(triplets, 1):
            want["triplet_errors", f"{t}:{sum(i in wrong for i in block)}"] += 1
        if strand == "plus":
            want["hexamer_errors", str(sum(i in wrong for i in range(21, 27)))] += 1
        haplotypes.append(tuple((i, window[i]) for i in wrong))
    for group, members in (("1", [h for h in haplotypes if len(h) == 1]), ("2", [h for h in haplotypes if len(h) == 2]),
                           ("3+", [h for h in haplotypes if len(h) >= 3])):
        sizes = Counter(members).values()
        want["haplotype", f"{group}:distinct"] = len(sizes)
        want["haplotype", f"{group}:largest"] = max(sizes, default=0)
        want["haplotype", f"{group}:reads_in_repeated"] = sum(n for n in sizes if n > 1)
        for n, c in Counter(sizes).items():
            want["haplotype_multiplicity", f"{group}:{n}"] = c
    got = {(table, key): value for table, key, value in T.matrix_tables(codes_of(reads, strand), strand)}
    assert got == {k: v for k, v in want.items() if v}


def test_recurrence_null_against_the_exact_expectation():
    """Errors seen at four positions only, one read base at each: a read with three errors has one of four haplotypes,
    with probabilities of the conditional law, so the expected number of reads in repeated haplotypes is exact."""
    positions = (2, 9, 20, 41)
    reads = []
    for left_out, copies in zip(positions, (1, 1, 2, 3)):
        reads += [substituted("minus", *[p for p in positions if p != left_out])] * copies
    codes = codes_of(reads, "minus")
    out = T.recurrence(codes, "minus", B=4000, seed=2)
    assert out["reads"] == 7 and out["observed"] == 5        # the haplotypes seen twice and three times
    w = W.position_weights(codes > 0)
    index = [p - 1 for p in positions]
    weight = np.array([np.prod([w[j] for j in index if j != left_out]) for left_out in index])
    p = weight / weight.sum()
    n = len(reads)
    expected = float(sum(n * q * (1 - (1 - q) ** (n - 1)) for q in p))   # a read counts if another one equals it
    assert abs(out["null_mean"] - expected) < 0.1
    assert out["p2_5"] <= out["null_mean"] <= out["p97_5"] and out["ratio"] == pytest.approx(5 / out["null_mean"])
    assert T.recurrence(codes, "minus", B=50, seed=2) == T.recurrence(codes, "minus", B=50, seed=2)
    empty = T.recurrence(codes_of([CORRECT["minus"]] * 3, "minus"), "minus", B=10, seed=2)
    assert (empty["reads"], empty["observed"], empty["null_mean"], empty["ratio"]) == (0, 0, None, None)


def test_substitution_shares_and_a_position_without_errors():
    codes = codes_of([substituted("plus", 1), substituted("plus", 1), CORRECT["plus"]], "plus")
    shares = T.substitution_shares(codes, "plus")
    reference = CORRECT["plus"][13:58]
    assert np.allclose(shares.sum(axis=1), 1)
    assert sorted(shares[0]) == [0, 0, 0, 1]
    assert shares[1]["ACGT".index(reference[1])] == 0 and sorted(shares[1])[1:] == pytest.approx([1 / 3] * 3)


@pytest.mark.parametrize("strand", ["minus", "plus"])
def test_collapsed_sets_of_section_7(strand):
    one, three, other = substituted(strand, 4), substituted(strand, 4, 5, 6), substituted(strand, 30, 31, 32)
    codes = codes_of([CORRECT[strand]] * 2 + [one] * 3 + [three] * 4 + [other], strand)
    assert len(T.collapsed(codes, 3)) == 2 + 3 + 2 and len(T.collapsed(codes, 1)) == 2 + 1 + 2
    ratios = T.frame_ratios(T.collapsed(codes, 1), strand)
    by_hand = T.frame_ratios(codes_of([CORRECT[strand]] * 2 + [one, three, other], strand), strand)
    assert ratios == pytest.approx(by_hand)


@pytest.mark.parametrize("strand", ["minus", "plus"])
def test_section_5_numbers_equal_the_functions_of_the_statistic(strand):
    rng = np.random.default_rng(3)
    codes = np.where(rng.random((600, 45)) < 0.05, rng.integers(1, 5, (600, 45)), 0).astype(np.uint8)
    out = T.within_triplet(codes, strand, B=20, seed=1)
    ref = W.descriptive_report(codes > 0, B=20, seed=1, geometry=strand)
    for key in ("R0", "R1", "R2", "E", "D", "G", "n_pairs", "n_zero_O", "n_zero_E"):
        assert out[key] == pytest.approx(ref[key]), key
    for name in ("null_refit", "null_fixed"):
        assert out[name]["null_mean"] == pytest.approx(ref[name]["null_mean"])
    assert ("hexamer" in out) == (strand == "plus")


@pytest.mark.parametrize("strand", ["minus", "plus"])
def test_empty_sets_and_sets_without_pairs_are_not_estimable(strand):
    nothing = T.set_statistics(codes_of([], strand), strand, "S0-model", SMALL_B)
    single = T.set_statistics(codes_of([substituted(strand, 7)] * 3 + [CORRECT[strand]], strand), strand, "S0-model",
                              SMALL_B)
    for out in (nothing, single):
        w = out["within_triplet"]
        assert w["D"] is w["null_refit"] is w["null_fixed"] is w["G"] is w["E"] is None and w["reads_2plus"] == 0
        assert out["recurrence"]["null_mean"] is None
        json.dumps(out, allow_nan=False)
    assert nothing["within_triplet"]["N"] == 0 and single["within_triplet"]["N"] == 4
    assert T.matrix_tables(codes_of([], strand), strand) == [("reads", "all", 0)]


def test_s2_description_of_one_deletion_in_a_run_of_four():
    """Reference GGGG at indices 12 to 15: one G less has four optimal alignments in one class. The window starts at
    index 13, so the deletion is in the window in three of them and outside it in one."""
    reference = CORRECT["minus"]
    assert reference[12:16] == "GGGG" and reference[11] != "G" != reference[16]
    out = T.s2_read(reference, reference[:12] + reference[13:])
    assert out["usable"] and out["nomerge"]
    read = out["read"]
    assert read["substitutions"] == () and read["totals"] == (0, 0, 1) and read["blocks_events"] == (1, 1)
    assert read["deletion_any"] == (1, 2, 3) and read["deletion_all"] == ()
    assert read["boundary"] == dict(boundary_sensitive=True, touch_any=True, touch_all=False)
    assert out["window"]["main"] is True


def test_s2_substitutions_do_not_depend_on_the_alignment_chosen_in_a_class():
    from analysis import alignment_signature as A
    rng = random.Random(31)
    checked = 0
    while checked < 60:
        reference = CORRECT[rng.choice(("minus", "plus"))]
        span = reference
        for _ in range(rng.randint(1, 3)):
            kind, i = rng.choice(("sub", "ins", "del")), rng.randrange(len(span))
            span = (span[:i] + rng.choice("ACGT") + span[i + 1:] if kind == "sub" else
                    span[:i] + rng.choice("ACGT") + span[i:] if kind == "ins" else span[:i] + span[i + 1:])
        cost, n = A.optimum(reference, span)
        if not 1 < n <= 64:
            continue
        for cls in A.shift_classes(reference, span, A.optimal_alignments(reference, span)):
            seen = {(tuple((i, b) for k, i, b in ev if k == "X"), sum(len(b) for k, _, b in ev if k == "I"),
                     sum(len(b) for k, _, b in ev if k == "D"))
                    for ev in (A.events(reference, span, o) for o in cls)}
            assert len(seen) == 1
            checked += len(cls) > 1


def test_end_to_end_report_is_reproducible_and_marks_test_runs(tmp_path):
    records = list(random_records(n=80, seed=5))
    zp, out = pipeline(tmp_path, records, B=SMALL_B)
    T.build(zp, tmp_path / "reg", tmp_path / "sets", tmp_path / "two", B=SMALL_B, jobs=2)
    for name in ("tables.tsv", "statistics.json", "report.md"):
        assert (out / name).read_bytes() == (tmp_path / "two" / name).read_bytes(), name
    assert sorted(p.name for p in out.iterdir()) == ["report.md", "run_report.json", "statistics.json", "tables.tsv"]
    stats = json.loads((out / "statistics.json").read_text())
    assert stats["registered_B"] is False and list(stats["files"]) == sorted(R.SELF_FILES)
    for f in stats["files"].values():
        assert sorted(f["sets"]) == sorted(T.MATRIX_SETS)
        for set_name in T.MATRIX_SETS:
            assert ("second_seed_recurrence" in f["sets"][set_name]["robustness"]) == (set_name in T.PRIMARY_SETS)
            assert f["sets"][set_name]["recurrence"]["B"] == SMALL_B[
                "recurrence_primary" if set_name in T.PRIMARY_SETS else "recurrence_other"]
    text = (out / "report.md").read_text(encoding="utf-8")
    assert "TEST RUN" in text and not any(phrase.lower() in text.lower() for phrase in FORBIDDEN)
    report = json.loads((out / "run_report.json").read_text())
    assert report["outputs"]["statistics.json"] == R.SA.hash_file(out / "statistics.json")[1]
    assert str(tmp_path) not in (out / "run_report.json").read_text() + text
    # N of every table equals the N of its statistic
    n = {(r["file"], r["set"]): int(r["value"]) for r in tables(out) if r["table"] == "reads"}
    for name, f in stats["files"].items():
        for set_name, st in f["sets"].items():
            assert st["within_triplet"]["N"] == n[name, set_name]


def test_report_refuses_inputs_that_do_not_belong_together(tmp_path):
    zp, out = pipeline(tmp_path, list(random_records(n=20, seed=6)), tables_only=True)
    def again(**changes):
        args = dict(zip_path=zp, registration=tmp_path / "reg", sets_dir=tmp_path / "sets", out_dir=tmp_path / "new",
                    tables_only=True)
        T.build(**dict(args, **changes))

    with pytest.raises(FileExistsError):
        again(out_dir=out)
    with pytest.raises(R.Fatal, match="not the one"):
        again(zip_path=archive_of(tmp_path / "other.zip", list(random_records(n=20, seed=7))))
    table = tmp_path / "sets/memberships.tsv"
    original = table.read_bytes()
    table.write_bytes(original.replace(b"\tin\t", b"\tno\t", 1))
    with pytest.raises(R.Fatal, match="memberships.tsv"):
        again()
    table.write_bytes(original)
    run_report = tmp_path / "sets/run_report.json"
    body = json.loads(run_report.read_text())
    body["script_sha256"]["analysis/track_b_02_sets.py"] = "0" * 64
    run_report.write_text(json.dumps(body))
    with pytest.raises(R.Fatal, match="rebuild"):
        again()
    assert not (tmp_path / "new").exists() and not [p for p in tmp_path.iterdir() if ".partial-" in p.name]
    command = subprocess.run([sys.executable, "-I", str(ROOT / "analysis/track_b_03_report.py"), str(zp),
                              "--registration", str(tmp_path / "reg"), "--sets", str(tmp_path / "sets"),
                              "--out", str(tmp_path / "new")], capture_output=True, text=True, cwd=tmp_path)
    assert command.returncode == 1 and "no report written" in command.stderr
