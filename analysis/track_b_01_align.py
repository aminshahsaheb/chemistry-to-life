"""Track B, step 1 (PREREG section 8, ALIGNMENT_SPEC.md): write the two alignment reports for a vector file.

    python3 -I analysis/track_b_01_align.py VECTORS.tsv --out DIR [--host-label TEXT]

This is the pipeline script. It calls the reference functions in analysis/alignment_signature.py.
It is not a second implementation. A match with the pinned sha256 files reproduces that reference;
it does not close the checklist item that asks for code written by somebody else.

Writes three files into DIR, completely or not at all:
  alignment_report.tsv   nine columns (ALIGNMENT_SPEC.md section 7)
  boundary_report.tsv    window membership over every optimal alignment (section 9)
  run_report.json        what may differ between machines

The input file is never modified. An output path must not be the input file. A violation of the
input contract writes nothing and leaves an existing output unchanged. Exit status: 0 written, 1
nothing written. No archive is opened, no real read is analysed, and no label is activated.
Standard library, plus the reference module already in this repository.
"""
import argparse
import datetime
import hashlib
import os
import platform
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analysis import alignment_signature as A  # noqa: E402
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis.track_b_00_register import git_state  # noqa: E402

OUTPUTS = ("alignment_report.tsv", "boundary_report.tsv", "run_report.json")
SCRIPTS = ("analysis/track_b_01_align.py", "analysis/alignment_signature.py")
PINNED = {
    "vectors": ROOT / "analysis/results/alignment_test_vectors.tsv",
    "alignment": ROOT / "analysis/results/alignment_test_vectors.reference_output.tsv",
    "boundary": ROOT / "analysis/results/alignment_test_vectors.boundary_output.tsv",
}


class Fatal(Exception):
    """The reports cannot be written. Nothing is written."""


def _dump(obj) -> bytes:
    return (json_dumps(obj)).encode("ascii")


def json_dumps(obj) -> str:
    import json
    return json.dumps(obj, sort_keys=True, indent=1, ensure_ascii=True) + "\n"


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def align(in_path, out_dir, host_label=None, command=()):
    """Write the two reports and the run report. Raises Fatal and writes nothing when that is impossible."""
    in_path, out_dir = Path(in_path), Path(out_dir)
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    if not in_path.is_file():
        raise Fatal(f"{in_path.name} is not a readable file")
    out_dir.mkdir(parents=True, exist_ok=True)
    targets = {name: out_dir / name for name in OUTPUTS}
    for target in targets.values():
        if target.exists() and os.path.samefile(in_path, target):
            raise Fatal("an output path is the input file")
    try:
        vectors = A.read_vectors(in_path)
        alignment = A.run_vectors(vectors).encode("utf-8")
        boundary = A.run_boundary(vectors).encode("utf-8")
    except ValueError as e:
        raise Fatal(f"input error: {e}") from None
    except OSError as e:
        raise Fatal(str(e)) from None
    input_sha = SA.hash_file(in_path)[1]
    alignment_sha, boundary_sha = _sha256(alignment), _sha256(boundary)
    pinned_input = SA.hash_file(PINNED["vectors"])[1]
    same_input = input_sha == pinned_input
    commit, tree, changes = git_state(ROOT, out_dir.resolve())
    n_overflow = alignment.decode("utf-8").count("\t1\t\t\t\t\t\t\n")
    report = dict(
        schema="track_b_run_report/1", step="01_align", input_file=in_path.name, input_sha256=input_sha,
        n_reads=len(vectors), n_overflow=n_overflow,
        alignment_report_sha256=alignment_sha, boundary_report_sha256=boundary_sha,
        reproduces_pinned_alignment_report=alignment_sha == _sha256(PINNED["alignment"].read_bytes()) if same_input else None,
        reproduces_pinned_boundary_report=boundary_sha == _sha256(PINNED["boundary"].read_bytes()) if same_input else None,
        implementation="reference wrapper of analysis/alignment_signature.py; not an independent implementation",
        real_reads=False, labels_activated=False,
        commit=commit, tree=tree, local_changes=changes,
        script_sha256={p: SA.hash_file(ROOT / p)[1] for p in SCRIPTS},
        prereg_sha256=SA.hash_file(ROOT / "analysis/results/PREREG.md")[1],
        alignment_spec_sha256=SA.hash_file(ROOT / "analysis/results/ALIGNMENT_SPEC.md")[1],
        python=platform.python_version(), implementation_runtime=platform.python_implementation(),
        dependencies="standard library and analysis/alignment_signature.py", system=platform.system(),
        release=platform.release(), machine=platform.machine(), host_label=host_label or "not recorded",
        command=list(command), parameters=dict(window=list(A.WINDOW), limit=64), seeds=[],
        started_utc=started, finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        findings=[], notes=["no archive opened; no real read analysed"], exit_status=0)
    temps, created = {}, []
    try:
        blobs = {"alignment_report.tsv": alignment, "boundary_report.tsv": boundary, "run_report.json": _dump(report)}
        for name, data in blobs.items():
            temps[name] = out_dir / f"{name}.{os.getpid()}.tmp"
            with open(temps[name], "xb") as fh:
                created.append(temps[name])
                fh.write(data)
        for name in OUTPUTS:
            os.replace(temps[name], targets[name])
            created.remove(temps[name])
    finally:
        for temp in created:
            if temp.exists():
                temp.unlink()
    return report


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("vectors", help="tab-separated file: id, reference, read")
    ap.add_argument("--out", required=True, help="folder for the two reports and the run report")
    ap.add_argument("--host-label", help="a name for this machine in the run report; the machine's own name is not read")
    a = ap.parse_args(argv)
    command = ["track_b_01_align.py", Path(a.vectors).name, "--out", Path(a.out).name]
    if a.host_label:
        command += ["--host-label", a.host_label]
    try:
        report = align(Path(a.vectors).expanduser(), Path(a.out).expanduser(), host_label=a.host_label, command=command)
    except (Fatal, OSError) as e:
        print(f"not aligned, nothing written: {e}", file=sys.stderr)
        return 1
    print(report["n_reads"], "reads;", report["n_overflow"], "overflow")
    print("alignment report sha256", report["alignment_report_sha256"])
    print("boundary report sha256", report["boundary_report_sha256"])
    if report["reproduces_pinned_alignment_report"] is not None:
        print("reproduces pinned reports:", report["reproduces_pinned_alignment_report"] and report["reproduces_pinned_boundary_report"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
