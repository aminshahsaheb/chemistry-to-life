"""Run the code of one checkout on a table of synthetic reads (columns id, strand, read): steps 0, 2 and 3 of Track B.

    python3 -I -B run.py CHECKOUT READS.tsv OUTDIR

CHECKOUT is a clean checkout of the commit under test; every module comes from it. READS.tsv holds reads of both
strands. They are put into an archive with the member layout of the real one, each of the seven files holding the reads
of its strand, and the three steps are run with the registered numbers of draws. Written into OUTDIR (must not exist):
registration/, sets/, report/. The archive itself is written to a temporary folder and not kept."""
import csv
import sys
import tempfile
from pathlib import Path


def main():
    checkout, reads, out = (Path(a).resolve() for a in sys.argv[1:4])
    sys.path[:0] = [str(checkout), str(checkout / "tests")]
    from analysis import track_b_00_register as R
    from analysis import track_b_02_sets as S
    from analysis import track_b_03_report as T
    from test_track_b import expected_for
    from test_track_b_sets import archive_of

    with open(reads, encoding="utf-8", newline="") as fh:
        records = [(r["strand"], r["read"] or "") for r in csv.DictReader(fh, delimiter="\t")]
    out.mkdir()
    command = ["python3", "-I", "-B", "run.py", "<checkout>", reads.name, out.name]
    with tempfile.TemporaryDirectory() as tmp:
        archive = archive_of(Path(tmp) / "synthetic.zip", records)
        R.register(archive, out / "registration", expect=expected_for(archive), command=command)
        S.build(archive, out / "registration", out / "sets", command=command)
        T.build(archive, out / "registration", out / "sets", out / "report", command=command)
    print(f"{len(records)} records run")


if __name__ == "__main__":
    main()
