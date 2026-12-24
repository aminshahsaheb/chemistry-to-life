"""Track B pipeline, step 0 (PREREG section 8, C-151): the registration script on a synthetic archive of the real layout.
No real read is used."""
import hashlib
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

from analysis import track_b_00_register as R

ROOT = Path(__file__).resolve().parents[1]
BASE = "fidelity_zenodo/self_analysis_zenodo/"


def build(path, files=None, extra=None, compression=zipfile.ZIP_DEFLATED):
    """A synthetic archive with the member layout of the real one; fixed time stamps, so equal content gives equal bytes."""
    content = {BASE + f"QT45{s}ref.fasta": f">{s}\n{R.CORRECT[s]}\n".encode() for s in R.STRANDS}
    for name in R.SELF_FILES:
        content[BASE + f"processed_self/{name}.fasta"] = b">r1\nACGTACGT\n>r2\nACGT\n"
    content["__MACOSX/" + BASE + "processed_self/._QTminusbyQT_def.fasta"] = b"not a fasta file"
    content.update(files or {})
    content.update(extra or {})
    with zipfile.ZipFile(path, "w") as z:
        for name, data in content.items():
            if data is None:
                continue
            info = zipfile.ZipInfo(name, date_time=(2020, 1, 1, 0, 0, 0))
            info.compress_type = compression
            z.writestr(info, data)
    return path


def expected_for(path):
    md5, sha = R.SA.hash_file(path)
    return dict(R.ARCHIVE, published_md5=md5, inventory_sha256=sha)


def outputs(d):
    return {n: (d / n).read_bytes() for n in R.OUTPUTS}


def test_registration_is_deterministic_and_the_manifest_holds_the_index_hash(tmp_path):
    a = build(tmp_path / "a.zip")
    (tmp_path / "other").mkdir()
    b = build(tmp_path / "other/renamed.zip")                  # same bytes, other name and folder
    assert a.read_bytes() == b.read_bytes()
    ra = R.register(a, tmp_path / "out_a", expect=expected_for(a), host_label="one")
    rb = R.register(b, tmp_path / "out_b", expect=expected_for(b), host_label="two")
    assert ra["exit_status"] == rb["exit_status"] == 0 and ra["findings"] == []
    for name in ("manifest.json", "record_index.tsv"):
        assert (tmp_path / "out_a" / name).read_bytes() == (tmp_path / "out_b" / name).read_bytes()
    m = json.loads((tmp_path / "out_a/manifest.json").read_text())
    index = (tmp_path / "out_a/record_index.tsv").read_bytes()
    assert m["record_index"]["sha256"] == hashlib.sha256(index).hexdigest() == ra["record_index_sha256"]
    assert ra["manifest_sha256"] == hashlib.sha256((tmp_path / "out_a/manifest.json").read_bytes()).hexdigest()
    assert ra["host_label"] == "one" and rb["archive_file"] == "renamed.zip"
    # record counts read equal to recorded, order kept, references recorded with version-independent facts
    lines = [x.split("\t") for x in index.decode().splitlines()]
    assert lines[0] == list(R.INDEX_COLUMNS) == m["record_index"]["columns"] and m["record_index"]["records"] == len(lines) - 1 == 7 * 2 + 2
    for f in m["fasta"]:
        rows = [x for x in lines[1:] if int(x[0]) == f["member"]]
        assert [int(x[1]) for x in rows] == list(range(1, f["records"] + 1))
    ref = {r["id"]: r for r in m["references"]}
    assert ref["minus"]["length"] == ref["plus"]["length"] == 74 and ref["plus"]["equals_pipeline_reference"]
    assert ref["plus"]["sequence_sha256"] == hashlib.sha256(R.CORRECT["plus"].encode()).hexdigest()
    assert str(tmp_path) not in (tmp_path / "out_a/manifest.json").read_text() + (tmp_path / "out_a/run_report.json").read_text()


def test_registration_geometry_is_the_geometry_of_the_statistic():
    from analysis import within_triplet_test as W
    assert R.TRIPLETS["minus"] == [[13 + b[0], 13 + b[-1] + 1] for b in W.MINUS_BLOCKS]
    plus = [[13 + W.PLUS_COLUMNS[b[0]], 13 + W.PLUS_COLUMNS[b[-1]] + 1] for b in W.PLUS39_BLOCKS]
    assert R.TRIPLETS["plus"] == plus
    assert R.HEXAMER["plus"] == [13 + W.HEXAMER_COLUMNS[0], 13 + W.HEXAMER_COLUMNS[-1] + 1]


def test_one_changed_byte_changes_the_hashes(tmp_path):
    name = BASE + "processed_self/QTminusbyQT_NNN.fasta"
    a = build(tmp_path / "a.zip")
    b = build(tmp_path / "b.zip", files={name: b">r1\nACGTACGA\n>r2\nACGT\n"})
    out = [R.register(p, tmp_path / f"o{k}", expect=expected_for(p)) for k, p in enumerate((a, b))]
    m = [json.loads((tmp_path / f"o{k}/manifest.json").read_text()) for k in (0, 1)]
    changed = [x["path"] for x, y in zip(m[0]["members"], m[1]["members"]) if x["sha256"] != y["sha256"]]
    assert changed == [name]
    assert m[0]["archive"]["sha256"] != m[1]["archive"]["sha256"]
    # without record hashes the index cannot see a changed letter; the member hash and the archive hash do
    assert out[0]["record_index_sha256"] == out[1]["record_index_sha256"]
    hashed = [R.register(p, tmp_path / f"h{k}", expect=expected_for(p), record_hashes=True) for k, p in enumerate((a, b))]
    assert hashed[0]["record_index_sha256"] != hashed[1]["record_index_sha256"]
    # against the recorded values the changed archive is reported, not accepted silently
    r = R.register(b, tmp_path / "o2", expect=expected_for(a))
    assert r["exit_status"] == 2 and sum("differs" in f for f in r["findings"]) == 2


def test_bad_records_are_counted_listed_and_never_changed(tmp_path):
    name = BASE + "processed_self/QTminusbyQT_NNN.fasta"
    data = b">a\r\nACGT\r\n\r\n>b\nacgt\n>c\nACNT\n>d\n>e\tx\\y\nAC\nGT\n>a\n ACGT\n"
    a = build(tmp_path / "a.zip", files={name: data})
    r = R.register(a, tmp_path / "out", expect=expected_for(a), record_hashes=True)
    m = json.loads((tmp_path / "out/manifest.json").read_text())
    f = next(x for x in m["fasta"] if x["path"] == name)
    assert f["records"] == 6 and f["empty_lines"] == 1 and f["lines_with_cr"] == 3
    assert f["invalid"] == dict(empty_sequence=[[4, 4]], letter_outside_ACGT=[[2, 3], [6, 6]], empty_identifier=[])
    assert f["repeated_identifier"] == [[6, 1]]
    assert f["base_counts"]["other"] == {"a": 1, "c": 1, "g": 1, "t": 1, "N": 1, " ": 1}
    assert f["length_distribution"] == [[0, 1], [4, 4], [5, 1]]
    assert r["exit_status"] == 2 and r["findings"] == [f"{name}: 1 records repeat an identifier"]
    rows = [x.split("\t") for x in (tmp_path / "out/record_index.tsv").read_text().splitlines()]
    rows = [x for x in rows if x[0] == str(f["member"])]
    assert [x[2] for x in rows] == ["a", "b", "c", "d", "e\\x09x\\\\y", "a"]
    assert [x[5] for x in rows] == ["1", "0", "0", "0", "1", "0"] and [x[6] for x in rows] == ["0"] * 5 + ["1"]
    assert rows[1][4] == hashlib.sha256(b"acgt").hexdigest()            # the bytes as they are, no upper-casing
    assert m["record_index"]["columns"] == R.index_columns(True) and m["record_index"]["record_hashes"] is True
    plain = R.register(a, tmp_path / "plain", expect=expected_for(a))     # the default leaves the hashes out
    short = [x.split("\t") for x in (tmp_path / "plain/record_index.tsv").read_text().splitlines()]
    assert short[0] == list(R.INDEX_COLUMNS) and plain["record_index_sha256"] != r["record_index_sha256"]
    assert [x for x in short[1:] if x[0] == str(f["member"])] == [x[:4] + x[5:] for x in rows]


def test_findings_for_wrong_reference_and_missing_or_doubled_members(tmp_path):
    a = build(tmp_path / "a.zip",
              files={BASE + "QT45plusref.fasta": f">plus\n{R.CORRECT['plus'].replace('T', 'U')}\n".encode(),
                     BASE + "processed_self/QTplusby5TU_def.fasta": None},
              extra={"copy/" + BASE + "processed_self/QTminusbyQT_def.fasta": b">x\nACGT\n", "../outside.fasta": b">e\nACGT\n"})
    r = R.register(a, tmp_path / "out", expect=expected_for(a))
    text = "\n".join(r["findings"])
    assert r["exit_status"] == 2
    assert "reference plus" in text and "missing: self_analysis_zenodo/processed_self/QTplusby5TU_def.fasta" in text
    assert "more than once: self_analysis_zenodo/processed_self/QTminusbyQT_def.fasta" in text
    assert "suspicious_name" in text and not (tmp_path / "outside.fasta").exists()


def left_in(folder):
    return sorted(p.name for p in folder.iterdir())


def test_a_failed_registration_writes_nothing_and_keeps_old_outputs(tmp_path):
    work = tmp_path / "runs"
    good = build(tmp_path / "a.zip", compression=zipfile.ZIP_STORED)
    out = work / "out"
    R.register(good, out, expect=expected_for(good))
    before = outputs(out)
    broken = tmp_path / "broken.zip"                              # one letter of a stored member changed: CRC error
    raw = bytearray(good.read_bytes())
    raw[raw.index(b"ACGTACGT")] ^= 1
    broken.write_bytes(bytes(raw))
    headless = build(tmp_path / "headless.zip", files={BASE + "processed_self/QTminusbyQT_NNN.fasta": b"ACGT\n>r\nAC\n"})
    for bad in (broken, headless, tmp_path / "nothing.zip"):
        with pytest.raises(R.Fatal):
            R.register(bad, work / "fresh", expect=expected_for(good))
        assert left_in(work) == ["out"]                           # no result folder and no partial folder
    with pytest.raises(R.Fatal, match="exists already"):          # an existing result is never touched
        R.register(good, out, expect=expected_for(good))
    assert outputs(out) == before and left_in(out) == sorted(R.OUTPUTS)


@pytest.mark.parametrize("step", ["second file", "third file", "rename"])
def test_a_failure_between_the_outputs_leaves_no_result_folder(tmp_path, monkeypatch, step):
    """GPT, round 28: with three renames a failure in the middle left a mixture of new and old files."""
    work = tmp_path / "runs"
    a = build(tmp_path / "a.zip")
    if step == "rename":
        def fail(*args, **kwargs):
            raise OSError("injected")
        monkeypatch.setattr(R.os, "rename", fail)
    else:
        calls, real = [], R._dump

        def dump(obj):
            calls.append(obj)
            if len(calls) == (1 if step == "second file" else 2):
                raise OSError("injected")
            return real(obj)
        monkeypatch.setattr(R, "_dump", dump)
    with pytest.raises(OSError, match="injected"):
        R.register(a, work / "out", expect=expected_for(a))
    assert left_in(work) == []


def test_an_output_is_never_the_input(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    zp = build(out / "manifest.json")                             # the archive sits where an output would go
    before = zp.read_bytes()
    with pytest.raises(R.Fatal, match="exists already"):
        R.register(zp, out, expect=expected_for(zp))
    assert zp.read_bytes() == before and left_in(tmp_path) == ["out"]


def test_an_unexpected_fasta_file_among_the_processed_reads_is_a_finding(tmp_path):
    name = BASE + "processed_self/extra_run.fasta"
    a = build(tmp_path / "a.zip", extra={name: b">x\nACGT\n"})
    r = R.register(a, tmp_path / "out", expect=expected_for(a))
    assert r["exit_status"] == 2 and len(r["findings"]) == 1 and "not one of the seven" in r["findings"][0]


def test_command_line_in_isolated_mode_exit_codes(tmp_path):
    a = build(tmp_path / "a.zip")                                 # a synthetic archive is not the published one
    run = [sys.executable, "-I", str(ROOT / "analysis/track_b_00_register.py")]
    r = subprocess.run(run + [str(a), "--out", str(tmp_path / "out")], capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 2 and "FINDING: md5" in r.stderr and "manifest sha256" in r.stdout
    report = json.loads((tmp_path / "out/run_report.json").read_text())
    assert report["command"] == ["python3", "-I", "analysis/track_b_00_register.py", "a.zip", "--out", "out"]
    assert report["isolated_mode"] is True
    assert report["host_label"] == "not recorded" and len(report["prereg_sha256"]) == 64
    manifest = json.loads((tmp_path / "out/manifest.json").read_text())
    assert manifest["archive"]["record_version"] == "not_resolved" and manifest["record_index"]["identifier_rule"]
    r = subprocess.run(run + [str(tmp_path / "no.zip"), "--out", str(tmp_path / "out2")], capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 1 and "nothing written" in r.stderr and not (tmp_path / "out2").exists()
