"""Track B, step 0 (PREREG section 8): register the input bytes of fidelity_zenodo.zip and never change them.

    python3 -I analysis/track_b_00_register.py ARCHIVE.zip --out DIR [--record-hashes] [--host-label TEXT]

DIR must not exist. Three files are written into it:
  manifest.json      facts about the input bytes only: the same input and options give the same bytes on any machine
  record_index.tsv   one line per FASTA record (large for the real archive; the manifest holds its sha256);
                     --record-hashes adds the sha256 of every sequence (about 250 MB more on the real archive)
  run_report.json    everything that may differ between runs
The three files are built in a folder DIR.partial-* beside DIR and that folder is renamed to DIR at the end, so DIR
holds all three or does not exist. A run that is killed may leave a DIR.partial-* folder; it can be deleted.

Exit status: 0 registered; 2 registered and written, but with findings that somebody must look at (listed on the
screen and in the run report); 1 nothing written. The archive is read in place, no member is extracted, no record is
dropped, renamed or changed. Standard library only. No read is aligned and no read-level statistic is computed.
"""
import argparse
import datetime
import hashlib
import io
import json
import os
import platform
import subprocess
import sys
import zipfile
import zlib
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis.track_b_io import new_folder, write_durably  # noqa: E402
from analysis.track_a_authors_filter import CORRECT  # noqa: E402

SCHEMA = "track_b_register/2"
STRANDS = ("minus", "plus")
SELF_FILES = ("QTminusby5TU_NNN", "QTminusby5TU_def", "QTminusbyQT_NNN", "QTminusbyQT_def", "QTplusby5TU_def",
              "QTplusby5TU_defhex", "QTplusbyQT_defhex")
REFERENCE_MEMBERS = {s: f"self_analysis_zenodo/QT45{s}ref.fasta" for s in STRANDS}
EXPECTED_MEMBERS = tuple(f"self_analysis_zenodo/processed_self/{n}.fasta" for n in SELF_FILES) + tuple(REFERENCE_MEMBERS.values())
ARCHIVE = dict(name="fidelity_zenodo.zip", doi="10.5281/zenodo.13891380", url="https://zenodo.org/records/13891380",
               record_version="not_resolved", published_md5=SA.EXPECTED_MD5,
               record_version_note="the archive carries no version label; the record is named by DOI and published md5",
               inventory_sha256="55ef6094a1ec706d34535acd329ef5ddcb9a9ef1adb29b780930efb15eda95ee")
WINDOW = (13, 58)      # 0-based, half-open positions of the 74-nt reference
TRIPLETS = {"minus": [[i, i + 3] for i in range(13, 58, 3)],
            "plus": [[i, i + 3] for i in range(13, 34, 3)] + [[i, i + 3] for i in range(40, 58, 3)]}
HEXAMER = {"minus": None, "plus": [34, 40]}
INDEX_COLUMNS = ("member", "record", "identifier", "length", "valid", "repeated_identifier")
HASH_COLUMN = "sequence_sha256"      # written after "length" only with --record-hashes
IDENTIFIER_RULE = "the whole header line after '>', not cut at the first space"
PROCESSED = "self_analysis_zenodo/processed_self"
OUTPUTS = ("record_index.tsv", "manifest.json", "run_report.json")
SCRIPTS = ("analysis/track_b_00_register.py", "analysis/track_b_io.py", "analysis/stage_a_inventory.py",
           "analysis/track_a_authors_filter.py",
           "analysis/qt45_sequence_check.py")
MAX_HASHED_CHANGE = 50 * 1024 ** 2


def index_columns(record_hashes):
    cols = list(INDEX_COLUMNS)
    if record_hashes:
        cols.insert(cols.index("length") + 1, HASH_COLUMN)
    return cols


class Fatal(Exception):
    """Something that makes the registration impossible: nothing is written."""


def escape(raw: bytes) -> str:
    """Identifier or sequence bytes as one TSV-safe string: bytes outside printable ASCII as \\xNN, backslash doubled."""
    text = raw.decode("latin-1")
    if text.isascii() and text.isprintable() and "\\" not in text:
        return text
    return "".join("\\\\" if c == 92 else chr(c) if 32 <= c < 127 else f"\\x{c:02x}" for c in raw)


def ranges(numbers):
    """Sorted record numbers as [first, last] runs."""
    out = []
    for n in numbers:
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return out


def records(stream, stats):
    """(header bytes, sequence bytes) of a FASTA byte stream. A line end (LF or CRLF) is removed and nothing else:
    no case folding, no trimming, no letter replaced. Empty lines and CR ends are counted."""
    header, parts = None, []
    for number, line in enumerate(stream, 1):
        if line.endswith(b"\n"):
            line = line[:-1]
        if line.endswith(b"\r"):
            line = line[:-1]
            stats["lines_with_cr"] += 1
        if line.startswith(b">"):
            if header is not None:
                yield header, b"".join(parts)
            header, parts = line[1:], []
        elif not line:
            stats["empty_lines"] += 1
        elif header is None:
            raise Fatal(f"line {number}: data before the first header")
        else:
            parts.append(line)
    if header is not None:
        yield header, b"".join(parts)


def _named(items, member):
    """Pass records through; a failure names the member it happened in."""
    try:
        yield from items
    except Fatal as e:
        raise Fatal(f"member {member!r}: {e}")


def scan_fasta(zf, info, member_id, write, record_hashes):
    """Count one FASTA member and write one index line per record. Returns (summary, first record or None)."""
    stats = dict(empty_lines=0, lines_with_cr=0)
    lengths, bases, other = Counter(), Counter(), Counter()
    seen, repeated, empty_seq, bad_letter, empty_id = {}, [], [], [], []
    first, n = None, 0
    with zf.open(info) as raw, io.BufferedReader(raw, 1 << 20) as stream:
        for header, seq in _named(records(stream, stats), info.filename):
            n += 1
            if first is None:
                first = (header, seq)
            lengths[len(seq)] += 1
            for letter in "ACGT":
                bases[letter] += seq.count(ord(letter))
            rest = seq.translate(None, b"ACGT")
            if rest:
                other.update(rest)
                bad_letter.append(n)
            if not seq:
                empty_seq.append(n)
            if not header:
                empty_id.append(n)
            prior = seen.setdefault(header, n)
            if prior != n:
                repeated.append([n, prior])
            digest = f"{hashlib.sha256(seq).hexdigest()}\t" if record_hashes else ""
            write(f"{member_id}\t{n}\t{escape(header)}\t{len(seq)}\t{digest}"
                  f"{int(bool(seq) and not rest)}\t{int(prior != n)}\n")
    summary = dict(member=member_id, path=info.filename, records=n, length_distribution=sorted(lengths.items()),
                   base_counts=dict(A=bases["A"], C=bases["C"], G=bases["G"], T=bases["T"],
                                    other={escape(bytes([c])): k for c, k in other.items()}),
                   invalid=dict(empty_sequence=ranges(empty_seq), letter_outside_ACGT=ranges(bad_letter),
                                empty_identifier=ranges(empty_id)),
                   repeated_identifier=repeated, **stats)
    return summary, first


def git_state(root: Path, exclude: Path):
    """(commit, 'clean' | 'dirty' | 'unknown', local changes with their sha256). The output folder is left out."""
    def git(*args):
        return subprocess.run(["git", "-C", str(root), *args], capture_output=True, check=True).stdout

    try:
        commit = git("rev-parse", "HEAD").decode().strip()
        entries = iter(git("status", "--porcelain", "-z", "--untracked-files=all").split(b"\0"))
    except (OSError, subprocess.CalledProcessError):
        return None, "unknown", []
    changes = []
    for entry in entries:
        if not entry:
            continue
        state, name = entry[:2].decode(), entry[3:].decode("utf-8", "surrogateescape")
        if "R" in state or "C" in state:
            next(entries, None)      # the old name of a rename or copy follows as its own field
        path = (root / name).resolve()
        if path == exclude or exclude in path.parents:
            continue
        digest = SA.hash_file(path)[1] if path.is_file() and path.stat().st_size <= MAX_HASHED_CHANGE else None
        changes.append(dict(state=state, path=name, sha256=digest))
    return commit, "dirty" if changes else "clean", changes


def _scan(zip_path: Path, expect: dict, write_index, record_hashes: bool):
    """The manifest (without the index hash) and the findings."""
    findings = []
    md5, sha = SA.hash_file(zip_path)
    if md5 != expect["published_md5"]:
        findings.append(f"md5 of the archive differs from the published value: {md5}")
    if sha != expect["inventory_sha256"]:
        findings.append(f"sha256 of the archive differs from the stage A inventory: {sha}")
    with zipfile.ZipFile(zip_path) as zf:
        everything = zf.infolist()
        infos = [i for i in everything if not i.is_dir()]
        total = sum(i.file_size for i in infos)
        if total > SA.MAX_TOTAL_UNCOMPRESSED:
            raise Fatal(f"uncompressed size {total} is above the limit {SA.MAX_TOTAL_UNCOMPRESSED}")
        names = Counter(i.filename for i in infos)
        members, fasta, references, matches = [], [], {}, {e: [] for e in EXPECTED_MEMBERS}
        for member_id, info in enumerate(infos):
            junk = SA.macos_junk(info.filename)
            flags = [f for f, on in (("suspicious_name", SA.suspicious(info.filename)),
                                     ("duplicate_name", names[info.filename] > 1)) if on]
            findings += [f"member {info.filename!r}: {f}" for f in flags]
            members.append(dict(id=member_id, path=info.filename, size=info.file_size,
                                compressed_size=info.compress_size, crc32=f"{info.CRC:08x}",
                                sha256=SA.hash_member(zf, info), macos_metadata=junk, flags=flags))
            if junk or not info.filename.lower().endswith(SA.FASTA_EXT):
                continue
            summary, first = scan_fasta(zf, info, member_id, write_index, record_hashes)
            fasta.append(summary)
            for expected in EXPECTED_MEMBERS:
                if info.filename == expected or info.filename.endswith("/" + expected):
                    matches[expected].append(member_id)
            folder = info.filename.rpartition("/")[0]
            if (folder == PROCESSED or folder.endswith("/" + PROCESSED)) and not any(member_id in m for m in matches.values()):
                findings.append(f"member {info.filename!r}: FASTA file in processed_self that is not one of the seven")
            for strand, expected in REFERENCE_MEMBERS.items():
                if member_id in matches[expected]:
                    header, seq = first if first else (b"", b"")
                    same = summary["records"] == 1 and seq == CORRECT[strand].encode()
                    references[strand] = dict(
                        id=strand, member=member_id, path=info.filename, records=summary["records"],
                        identifier=escape(header), sequence=escape(seq), length=len(seq),
                        sequence_sha256=hashlib.sha256(seq).hexdigest(), equals_pipeline_reference=same,
                        window=list(WINDOW), triplets=TRIPLETS[strand], hexamer=HEXAMER[strand],
                        coordinates="0-based, half-open positions of the reference")
                    if not same:
                        findings.append(f"reference {strand}: not exactly the one sequence the pipeline uses")
    missing = [e for e, m in matches.items() if not m]
    ambiguous = [e for e, m in matches.items() if len(m) > 1]
    findings += [f"expected member missing: {e}" for e in missing]
    findings += [f"expected member found more than once: {e}" for e in ambiguous]
    for f in fasta:
        if f["repeated_identifier"]:
            findings.append(f"{f['path']}: {len(f['repeated_identifier'])} records repeat an identifier")
        if f["invalid"]["empty_identifier"]:
            findings.append(f"{f['path']}: records with an empty identifier")
    manifest = dict(
        schema=SCHEMA,
        archive=dict(name=expect["name"], doi=expect["doi"], url=expect["url"], record_version=expect["record_version"],
                     record_version_note=expect["record_version_note"],
                     size=zip_path.stat().st_size, md5=md5, sha256=sha, published_md5=expect["published_md5"],
                     md5_matches_published=md5 == expect["published_md5"], members=len(members),
                     directory_entries=len(everything) - len(infos), uncompressed_size=total,
                     integrity="every member was read to the end and passed its CRC32 check"),
        members=members, fasta=fasta, references=[references[s] for s in STRANDS if s in references],
        expected_files=dict(missing=missing, ambiguous=ambiguous))
    return manifest, findings


def _dump(obj) -> bytes:
    return (json.dumps(obj, sort_keys=True, indent=1, ensure_ascii=True) + "\n").encode("ascii")


def register(zip_path, out_dir, expect=ARCHIVE, host_label=None, command=(), record_hashes=False):
    """Register one archive. Returns the run report; raises Fatal and writes nothing when that is impossible.
    out_dir must not exist; it appears, with all three files, by one rename, or not at all."""
    zip_path, out_dir = Path(zip_path), Path(out_dir)
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    if not zip_path.is_file() or not zipfile.is_zipfile(zip_path):
        raise Fatal(f"{zip_path.name} is not a readable zip file")
    if os.path.lexists(out_dir) or not out_dir.name:
        raise Fatal(f"{out_dir.name or out_dir} exists already; name a new folder (nothing is ever overwritten)")
    with new_folder(out_dir) as staging:
        digest, lines = hashlib.sha256(), 0
        columns = index_columns(record_hashes)
        with open(staging / "record_index.tsv", "xb") as index:

            def write(text):
                nonlocal lines
                data = text.encode("ascii")
                index.write(data)
                digest.update(data)
                lines += 1

            write("\t".join(columns) + "\n")
            try:
                manifest, findings = _scan(zip_path, expect, write, record_hashes)
            except (zipfile.BadZipFile, zlib.error, EOFError, NotImplementedError, RuntimeError) as e:
                raise Fatal(f"the archive cannot be read: {e}")
            index.flush()
            os.fsync(index.fileno())
        manifest["record_index"] = dict(file="record_index.tsv", columns=columns, record_hashes=record_hashes,
                                        identifier_rule=IDENTIFIER_RULE, records=lines - 1, sha256=digest.hexdigest(),
                                        escaping="bytes outside printable ASCII as \\xNN, a backslash doubled")
        manifest_bytes = _dump(manifest)
        commit, tree, changes = git_state(ROOT, staging.resolve())
        notes = [f"{f['path']}: {f['records']} records, of which with an empty sequence or a letter outside ACGT: "
                 f"{sum(b - a + 1 for k in ('empty_sequence', 'letter_outside_ACGT') for a, b in f['invalid'][k])}"
                 for f in manifest["fasta"]]
        report = dict(
            schema="track_b_run_report/1", step="00_register", archive_file=zip_path.name,
            manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(), record_index_sha256=digest.hexdigest(),
            commit=commit, tree=tree, local_changes=changes,
            script_sha256={p: SA.hash_file(ROOT / p)[1] for p in SCRIPTS},
            prereg_sha256=SA.hash_file(ROOT / "analysis/results/PREREG.md")[1],
            alignment_spec_sha256=SA.hash_file(ROOT / "analysis/results/ALIGNMENT_SPEC.md")[1],
            python=platform.python_version(), implementation=platform.python_implementation(),
            isolated_mode=bool(sys.flags.isolated),
            zlib=zlib.ZLIB_RUNTIME_VERSION, dependencies="standard library only", system=platform.system(),
            release=platform.release(), machine=platform.machine(), host_label=host_label or "not recorded",
            command=list(command), parameters=dict(expected_members=list(EXPECTED_MEMBERS), window=list(WINDOW),
                                                   record_hashes=record_hashes),
            seeds=[], started_utc=started,
            finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
            findings=findings, notes=notes, exit_status=2 if findings else 0)
        write_durably(staging / "manifest.json", manifest_bytes)
        write_durably(staging / "run_report.json", _dump(report))
    return report


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("archive", help="path of fidelity_zenodo.zip")
    ap.add_argument("--out", required=True, help="new folder for the three output files (must not exist)")
    ap.add_argument("--record-hashes", action="store_true", help="add the sha256 of every sequence to record_index.tsv")
    ap.add_argument("--host-label", help="a name for this machine in the run report; the machine's own name is not read")
    a = ap.parse_args(argv)
    # folders are removed from the recorded command so that a public report does not show a user name
    command = ["python3"] + (["-I"] if sys.flags.isolated else []) + ["analysis/track_b_00_register.py",
               Path(a.archive).name, "--out", Path(a.out).name]
    if a.record_hashes:
        command += ["--record-hashes"]
    if a.host_label:
        command += ["--host-label", a.host_label]
    try:
        report = register(Path(a.archive).expanduser(), Path(a.out).expanduser(), host_label=a.host_label, command=command,
                          record_hashes=a.record_hashes)
    except (Fatal, OSError) as e:      # FileExistsError of new_folder is an OSError
        print(f"not registered, nothing written: {e}", file=sys.stderr)
        return 1
    for line in report["notes"]:
        print(line)
    for line in report["findings"]:
        print("FINDING:", line, file=sys.stderr)
    print("manifest sha256", report["manifest_sha256"])
    print("record index sha256", report["record_index_sha256"])
    return report["exit_status"]


if __name__ == "__main__":
    raise SystemExit(main())
