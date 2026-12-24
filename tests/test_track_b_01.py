"""Track B pipeline, step 1: the alignment script on the committed vectors and on a broken file.
No real read is used. Matching the pinned sha256 reproduces the reference implementation; it is not an independent one."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

from analysis import track_b_01_align as B

ROOT = Path(__file__).resolve().parents[1]
VECTORS = ROOT / "analysis/results/alignment_test_vectors.tsv"


def test_the_committed_vectors_reproduce_both_pinned_reports(tmp_path):
    report = B.align(VECTORS, tmp_path / "out", command=["track_b_01_align.py", VECTORS.name, "--out", "out"])
    out = tmp_path / "out"
    assert (out / "alignment_report.tsv").read_bytes() == (ROOT / "analysis/results/alignment_test_vectors.reference_output.tsv").read_bytes()
    assert (out / "boundary_report.tsv").read_bytes() == (ROOT / "analysis/results/alignment_test_vectors.boundary_output.tsv").read_bytes()
    assert report["n_reads"] == 200 and report["real_reads"] is False and report["exit_status"] == 0
    assert report["reproduces_pinned_alignment_report"] is True
    assert report["reproduces_pinned_boundary_report"] is True
    assert report["implementation"].startswith("reference wrapper")
    assert report["n_overflow"] == sum(1 for line in (out / "alignment_report.tsv").read_text().splitlines()[1:] if line.split("\t")[2] == "1")


def test_a_bad_file_writes_nothing_and_keeps_the_old_output(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    kept = out / "alignment_report.tsv"
    kept.write_text("keep\n")
    bad = tmp_path / "bad.tsv"
    bad.write_bytes(b"\xef\xbb\xbfid\treference\tread\n")
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    with pytest.raises(B.Fatal, match="byte-order mark"):
        B.align(bad, out)
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


def test_the_output_is_never_the_input(tmp_path):
    victim = tmp_path / "alignment_report.tsv"
    victim.write_text("id\treference\tread\nx\tA\tA\n")
    before = victim.read_bytes()
    with pytest.raises(B.Fatal, match="input file"):
        B.align(victim, tmp_path)
    assert victim.read_bytes() == before


def test_command_line_exit_codes(tmp_path):
    run = [sys.executable, "-I", str(ROOT / "analysis/track_b_01_align.py")]
    missing = subprocess.run(run + [str(tmp_path / "no.tsv"), "--out", str(tmp_path / "out")], capture_output=True, text=True)
    assert missing.returncode == 1 and "nothing written" in missing.stderr and not (tmp_path / "out").exists()
    good = subprocess.run(run + [str(VECTORS), "--out", str(tmp_path / "out"), "--host-label", "test"], capture_output=True, text=True, cwd=tmp_path)
    assert good.returncode == 0 and "200 reads" in good.stdout
    report = json.loads((tmp_path / "out/run_report.json").read_text())
    assert report["command"] == ["track_b_01_align.py", VECTORS.name, "--out", "out", "--host-label", "test"]
    assert report["host_label"] == "test" and len(report["prereg_sha256"]) == 64
    assert report["step"] == "01_align"
