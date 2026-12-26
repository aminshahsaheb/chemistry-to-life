"""Track B, step 2 of the read pipeline (PREREG sections 3 and 8): status of every record and membership of the sets.

    python3 -I analysis/track_b_02_sets.py ARCHIVE.zip --registration DIR --out NEWDIR

S0-model and S1 keep a read only if every optimal alignment is the position-by-position one (the registered rule).
S0-anchor and S1-anchor also keep a read whose gapped optima only tie with it ("saving 0"); S0-save1 also keeps the
reads in which a gap saves one unit. All are written side by side while [OPEN-7] of the PREREG is open.

DIR is the folder written by track_b_00_register.py; the archive must be the registered one (same sha256). NEWDIR must
not exist and receives memberships.tsv (one line per record with the reason it entered or left each set),
sets.json (counts per file) and run_report.json. The archive is read in place; no record is changed or dropped.
No error position, rate or statistic is computed here. NOT TO BE RUN ON THE REAL ARCHIVE before the PREREG is frozen.
"""
import argparse
import datetime
import hashlib
import json
import platform
import sys
import zipfile
from collections import Counter
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis import track_b_00_register as R  # noqa: E402
from analysis import track_b_01_align as AL  # noqa: E402
from analysis.track_a_authors_filter import CORRECT, LEFT, LENGTH, RIGHT, STRAND, authors_filter, rc_dna  # noqa: E402
from analysis.track_b_io import new_folder, write_durably  # noqa: E402

SCHEMA = "track_b_sets/2"
S2_SPANS = range(72, 77)
SET_COLUMNS = ("s0_direct", "s0_model", "s0_anchor", "s0_save1", "s1", "s1_anchor", "s2", "s2_nomerge")
STATUS = {1: "empty record or a character outside ACGT", 2: "LEFT or RIGHT more than once", 3: "neither LEFT nor RIGHT",
          4: "LEFT only", 5: "RIGHT only", 6: "both once, RIGHT before LEFT", 7: "both once in order, span not 74",
          8: "both once in order, span 74"}
COLUMNS = ("member", "record", "status", "d2", "d2_repeat", "span_length", "s0_direct", "s0_model", "s1", "s2",
           "s2_nomerge", "s0_anchor", "s0_save1", "s1_anchor")
SCRIPTS = ("analysis/track_b_02_sets.py", "analysis/track_b_01_align.py", "analysis/alignment_signature.py",
           "analysis/track_b_00_register.py", "analysis/track_b_io.py", "analysis/stage_a_inventory.py",
           "analysis/track_a_authors_filter.py")


class Membership(NamedTuple):
    status: int          # first matching code of STATUS; computed for every record, independently of d2
    d2: bool             # the authors' filter, unchanged
    d2_repeat: bool
    repeat: bool         # LEFT or RIGHT more than once, in D2 or not
    span_length: int     # first LEFT to first RIGHT, 0 when a site is missing or RIGHT starts first
    s0_direct: str       # "in" or the first reason for staying out
    s0_model: str
    s1: str
    s2: str
    s2_nomerge: str
    s0_anchor: str
    s0_save1: str
    s1_anchor: str


def occurrences(text: str, site: str):
    """Start of every occurrence, overlapping ones included (str.count would miss them: RIGHT starts and ends in C)."""
    out, i = [], text.find(site)
    while i >= 0:
        out.append(i)
        i = text.find(site, i + 1)
    return out


def candidates(text: str, site: str):
    """Starts of every full-length window within Hamming distance 1 of the site. One of two halves of such a window is
    exact, so only the places where a half occurs are compared letter by letter."""
    half, found = len(site) // 2, set()
    for part, offset in ((site[:half], 0), (site[half:], half)):
        for i in occurrences(text, part):
            start = i - offset
            window = text[start:start + len(site)] if start >= 0 else ""
            if len(window) == len(site) and sum(a != b for a, b in zip(window, site)) <= 1:
                found.add(start)
    return sorted(found)


def span_of(record: str, start_left: int, start_right: int) -> str:
    """From the first letter of the LEFT site to the last of the RIGHT site, in the orientation of the reference."""
    return rc_dna(record[start_left:start_right + len(RIGHT)])


def s1_product(record: str) -> str:
    """The span of a record that is "in" S1: it has exactly one candidate for each primer site."""
    return span_of(record, candidates(record, LEFT)[0], candidates(record, RIGHT)[0])


def s2_product(record: str) -> str:
    """The span of a record that reaches the alignment step of S2: each primer site exact and once."""
    return span_of(record, occurrences(record, LEFT)[0], occurrences(record, RIGHT)[0])


def classify(record: str, strand: str) -> Membership:
    """PREREG section 3 for one record. `record` is the sequence as it stands in the FASTA file."""
    reference = CORRECT[strand]
    valid = bool(record) and not record.translate(str.maketrans("", "", "ACGT"))
    left, right = occurrences(record, LEFT), occurrences(record, RIGHT)
    repeat = len(left) > 1 or len(right) > 1
    span = 0
    if left and right and right[0] >= left[0]:
        span = right[0] + len(RIGHT) - left[0]
    if not valid:
        status = 1
    elif repeat:
        status = 2
    elif not left and not right:
        status = 3
    elif not right:
        status = 4
    elif not left:
        status = 5
    elif right[0] < left[0]:
        status = 6
    elif span != LENGTH:
        status = 7
    else:
        status = 8
    product = authors_filter(record)
    d2 = product is not None

    s0_direct = "not_d2" if not d2 else "invalid_record" if not valid else "in"

    if s0_direct != "in":
        s0_model = s0_anchor = s0_save1 = s0_direct
    elif repeat:
        s0_model = s0_anchor = s0_save1 = "primer_repeat"
    else:                                   # `product` has 74 letters, so a.saving is a number, overflow or not
        a = AL.align(reference, product)
        s0_model = "overflow" if a.overflow else "in" if a.gap_free else "internal_indel_or_ambiguous"
        s0_anchor = "in" if a.saving == 0 else "gap_cheaper"
        s0_save1 = "in" if a.saving <= 1 else "gap_cheaper_by_2_or_more"

    s1_anchor = None
    if not valid:
        s1 = "invalid_record"
    else:
        cl, cr = candidates(record, LEFT), candidates(record, RIGHT)
        if not cl or not cr:
            s1 = "no_candidate"
        elif len(cl) > 1 or len(cr) > 1:
            s1 = "several_candidates"
        elif cl[0] + len(LEFT) > cr[0]:
            s1 = "order_or_overlap"
        elif cr[0] + len(RIGHT) - cl[0] != LENGTH:
            s1 = "span_not_74"
        else:
            a = AL.align(reference, span_of(record, cl[0], cr[0]))
            s1 = "overflow" if a.overflow else "in" if a.gap_free else "gap_ambiguous"
            s1_anchor = "in" if a.saving == 0 else "gap_cheaper"
    s1_anchor = s1_anchor or s1            # a record that never reaches the alignment has the same reason in both

    if not valid:
        s2 = nomerge = "invalid_record"
    elif repeat:
        s2 = nomerge = "primer_repeat"
    elif not left or not right:
        s2 = nomerge = "primer_missing"
    elif left[0] + len(LEFT) > right[0]:
        s2 = nomerge = "order_or_overlap"
    elif span not in S2_SPANS:
        s2 = nomerge = "span_outside_72_76"
    else:
        a = AL.align(reference, span_of(record, left[0], right[0]))
        if a.overflow:
            s2 = nomerge = "overflow"
        else:
            s2 = "in" if a.one_class else "several_classes"
            nomerge = "in" if a.one_class_nomerge else "several_classes"
    return Membership(status, d2, d2 and repeat, repeat, span, s0_direct, s0_model, s1, s2, nomerge, s0_anchor,
                      s0_save1, s1_anchor)


class Tally:
    """Counts of one FASTA file."""

    def __init__(self):
        self.records = 0
        self.status, self.d2_status = Counter(), Counter()
        self.sets = {k: Counter() for k in SET_COLUMNS}
        self.gap_tied = Counter()
        self.overlap, self.d2_repeat_in_s0_direct = Counter(), 0
        self.recovered = {"s1": Counter(), "s2": Counter()}
        self.lengths = {k: Counter() for k in STATUS}
        self.spans_status7, self.spans_s2 = Counter(), Counter()

    def add(self, m: Membership, length: int):
        self.records += 1
        self.status[m.status] += 1
        self.lengths[m.status][length] += 1
        if m.d2:
            self.d2_status[m.status] += 1
        for name in self.sets:
            self.sets[name][getattr(m, name)] += 1
        if m.status == 7:
            self.spans_status7[m.span_length] += 1
        if m.s2 == "in":
            self.spans_s2[m.span_length] += 1
        if m.s0_direct == "in" and m.d2_repeat:
            self.d2_repeat_in_s0_direct += 1
        model, tolerant = m.s0_model == "in", m.s1 == "in"
        # in the anchored set but not in the strict one: a gapped alignment ties with the position-by-position one
        self.gap_tied["s0_anchor"] += m.s0_anchor == "in" and not model
        self.gap_tied["s1_anchor"] += m.s1_anchor == "in" and not tolerant
        self.overlap["both"] += model and tolerant
        self.overlap["s1_only"] += tolerant and not model
        self.overlap["s0_model_only"] += model and not tolerant
        for name in ("s1", "s2"):
            if getattr(m, name) == "in" and not m.d2:
                self.recovered[name][m.status] += 1

    def summary(self):
        d2 = sum(self.d2_status.values())
        return dict(
            d1=self.records, status={str(k): self.status[k] for k in STATUS}, d2=d2,
            d2_by_status={str(k): self.d2_status[k] for k in STATUS},
            s3=self.records - d2, s3_by_status={str(k): self.status[k] - self.d2_status[k] for k in STATUS},
            sets={k: dict(sorted(v.items())) for k, v in self.sets.items()},
            gap_tied={k: self.gap_tied[k] for k in ("s0_anchor", "s1_anchor")},
            s0_direct_in_with_d2_repeat=self.sets["s0_direct"]["in"],
            s0_direct_in_without_d2_repeat=self.sets["s0_direct"]["in"] - self.d2_repeat_in_s0_direct,
            s0_model_and_s1=dict(both=self.overlap["both"], s1_only=self.overlap["s1_only"],
                                 s0_model_only=self.overlap["s0_model_only"]),
            outside_d2_by_status={k: {str(s): n for s, n in sorted(v.items())} for k, v in self.recovered.items()},
            record_length_by_status={str(k): sorted(v.items()) for k, v in self.lengths.items() if v},
            span_length_of_status_7=sorted(self.spans_status7.items()),
            span_length_in_s2=sorted(self.spans_s2.items()))


def processed_members(manifest):
    """member id of each of the seven files, from the manifest; each must be there exactly once."""
    out = {}
    for name in R.SELF_FILES:
        wanted = f"{R.PROCESSED}/{name}.fasta"
        hit = [f for f in manifest["fasta"] if f["path"] == wanted or f["path"].endswith("/" + wanted)]
        if len(hit) != 1:
            raise R.Fatal(f"the registration lists {len(hit)} members for {wanted}")
        out[name] = hit[0]
    return out


def build(zip_path, registration, out_dir, command=()):
    zip_path, registration = Path(zip_path), Path(registration)
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    manifest_bytes = (registration / "manifest.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    if manifest.get("schema") != R.SCHEMA:
        raise R.Fatal("the registration folder was written by another version of step 0")
    if SA.hash_file(zip_path)[1] != manifest["archive"]["sha256"]:
        raise R.Fatal("this archive is not the registered one (sha256 differs)")
    members = processed_members(manifest)
    AL.align.cache_clear()
    with new_folder(out_dir) as staging:
        digest, files = hashlib.sha256(), {}
        with open(staging / "memberships.tsv", "xb") as table, zipfile.ZipFile(zip_path) as zf:

            def write(text):
                data = text.encode("ascii")
                table.write(data)
                digest.update(data)

            write("\t".join(COLUMNS) + "\n")
            infos = [i for i in zf.infolist() if not i.is_dir()]
            for name, entry in members.items():
                info, tally, strand = infos[entry["member"]], Tally(), STRAND[name]
                if info.filename != entry["path"]:
                    raise R.Fatal(f"member {entry['member']} is not {entry['path']}")
                stats = dict(empty_lines=0, lines_with_cr=0)
                with zf.open(info) as stream:
                    for number, (_header, sequence) in enumerate(R.records(stream, stats), 1):
                        record = sequence.decode("latin-1")
                        m = classify(record, strand)
                        tally.add(m, len(sequence))
                        write("\t".join((str(entry["member"]), str(number), str(m.status), str(int(m.d2)),
                                         str(int(m.d2_repeat)), str(m.span_length or ""), m.s0_direct, m.s0_model,
                                         m.s1, m.s2, m.s2_nomerge, m.s0_anchor, m.s0_save1, m.s1_anchor)) + "\n")
                if tally.records != entry["records"]:
                    raise R.Fatal(f"{name}: {tally.records} records read, {entry['records']} registered")
                files[name] = dict(member=entry["member"], strand=strand, **tally.summary())
                print(f"{name}: {tally.records} records done", file=sys.stderr)
        summary = dict(schema=SCHEMA, archive_sha256=manifest["archive"]["sha256"],
                       manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(), status_codes={str(k): v for k, v in STATUS.items()},
                       memberships=dict(file="memberships.tsv", columns=list(COLUMNS), sha256=digest.hexdigest()),
                       files=files)
        summary_bytes = R._dump(summary)
        commit, tree, changes = R.git_state(ROOT, staging.resolve())
        report = dict(
            schema="track_b_run_report/1", step="02_sets", archive_file=zip_path.name,
            sets_sha256=hashlib.sha256(summary_bytes).hexdigest(), memberships_sha256=digest.hexdigest(),
            manifest_sha256=summary["manifest_sha256"], commit=commit, tree=tree, local_changes=changes,
            script_sha256={p: SA.hash_file(ROOT / p)[1] for p in SCRIPTS},
            prereg_sha256=SA.hash_file(ROOT / "analysis/results/PREREG.md")[1],
            alignment_spec_sha256=SA.hash_file(ROOT / "analysis/results/ALIGNMENT_SPEC.md")[1],
            python=platform.python_version(), isolated_mode=bool(sys.flags.isolated),
            system=platform.system(), machine=platform.machine(), command=list(command), seeds=[],
            started_utc=started,
            finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
        write_durably(staging / "sets.json", summary_bytes)
        write_durably(staging / "run_report.json", R._dump(report))
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("archive", help="path of the registered fidelity_zenodo.zip")
    ap.add_argument("--registration", required=True, help="folder written by track_b_00_register.py")
    ap.add_argument("--out", required=True, help="new folder for the three output files (must not exist)")
    a = ap.parse_args(argv)
    command = ["python3"] + (["-I"] if sys.flags.isolated else []) + [
        "analysis/track_b_02_sets.py", Path(a.archive).name, "--registration", Path(a.registration).name,
        "--out", Path(a.out).name]
    try:
        build(Path(a.archive).expanduser(), Path(a.registration).expanduser(), Path(a.out).expanduser(), command)
    except (R.Fatal, OSError, ValueError, KeyError, zipfile.BadZipFile) as e:
        print(f"no sets written: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
