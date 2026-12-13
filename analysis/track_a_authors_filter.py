"""Track A of gate 2: apply the AUTHORS' own read filter to the processed FASTA files of the Zenodo archive and
print what their notebook prints (cells 1-2 of self_fid_slim.ipynb: reads kept, perfect reads, fraction).

Why: it is the one real-data step that has no analysis choices. The rules are the authors' code, copied below with
the line numbers of the notebook text (885 lines, sha256 dbd5c058...a6bb2, produced by analysis/stage_a_inventory.py).
It tells us (1) whether the filter and the file-to-reaction mapping are read correctly, (2) the denominator of the
authors' perfect fractions (reads that pass the filter, not all reads), (3) how many reads the filter discards.
It fits no model and builds no per-read error matrix; that is Track B (analysis/qt45_fastq_plan.md).

Registered BEFORE any run (ledger C-70): if the mapping and the reading of the filter are right, the perfect fraction
(perfect / kept) is 0.109 for QTminusbyQT_NNN and 0.434 for QTplusbyQT_defhex, to the rounding of the paper's 10.9 % and
43.4 %. A mismatch rejects the mapping or my reading, and is itself the result.

Run on the machine that holds the downloaded zip (isolated mode keeps the zip's folder off the import path):
    python3 -I analysis/track_a_authors_filter.py ~/Downloads/fidelity_zenodo.zip [--limit N] [--out DIR]
Nothing is extracted or executed; the zip is read in place. Everything in the zip is untrusted data.
"""
import argparse
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analysis import stage_a_inventory as SA  # noqa: E402

LEFT = "GATGCCATGCCGACCC"    # notebook line 80
RIGHT = "CGGTTGGCAGCCC"      # notebook line 81
LENGTH = 74                  # notebook line 104 (len(tmp_seq)==74)
CORRECT = {                  # notebook lines 119 (minus) and 512 (plus); equal to the reference files (checked below)
    "minus": "GGGCTGCCAACCGGGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGCGGGTCGGCATGGCATC",
    "plus": "GGGCTGCCAACCGGGCAGGGCAGCGCAGTCGGACATTGATAACGGAATCGAGCCCGCCGGGTCGGCATGGCATC",
}
STRAND = {                   # notebook lines 84-90, 113-116, 507-509
    "QTminusbyQT_def": "minus", "QTminusbyQT_NNN": "minus", "QTminusby5TU_def": "minus", "QTminusby5TU_NNN": "minus",
    "QTplusbyQT_defhex": "plus", "QTplusby5TU_def": "plus", "QTplusby5TU_defhex": "plus",
}
PREDICTION = {"QTminusbyQT_NNN": 0.109, "QTplusbyQT_defhex": 0.434}   # registered before the run, ledger C-70
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rc_dna(seq):
    """Notebook lines 12-16: reverse complement, characters outside ACGT are kept unchanged."""
    return "".join(COMPLEMENT.get(b, b) for b in reversed(seq))


def authors_filter(seq):
    """Notebook lines 99-107. Both primer sites must occur exactly as substrings; the span from the start of LEFT
    to the end of RIGHT (first occurrences) must be exactly 74 nt; it is returned reverse-complemented. Otherwise None."""
    if LEFT in seq and RIGHT in seq:
        li = seq.index(LEFT)
        ri = seq.index(RIGHT)
        tmp = seq[li:ri + len(RIGHT)]
        if len(tmp) == LENGTH:
            return rc_dna(tmp)
    return None


def count_member(zf, info, correct, limit=None):
    total = kept = perfect = 0
    for _header, _n, seq in SA.fasta_records(zf, info, limit=limit):
        total += 1
        r = authors_filter(seq)
        if r is not None:
            kept += 1
            if r == correct:
                perfect += 1
    return total, kept, perfect


def reference_check(zf, infos):
    """Does the notebook's 'correct_sequence' equal the reference FASTA in the archive (T/U-insensitive)?"""
    out = {}
    for strand in ("minus", "plus"):
        hit = [i for i in infos if i.filename.replace("\\", "/").endswith(f"QT45{strand}ref.fasta")]
        if not hit:
            out[strand] = None
            continue
        recs = list(SA.fasta_records(zf, hit[0], limit=1))
        out[strand] = bool(recs) and recs[0][2].upper().replace("U", "T") == CORRECT[strand]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("zip_path")
    ap.add_argument("--limit", type=int, default=0, help="only the first N records of each file (a quick smoke test; the result is then PARTIAL)")
    ap.add_argument("--out", default="analysis/results")
    a = ap.parse_args(argv)
    zp = Path(a.zip_path).expanduser()
    if zp.is_dir():
        sys.exit(f"{zp} is a folder, not a zip (Safari unpacks downloads by default; download again with automatic opening switched off, or with curl).")
    if not zp.exists():
        sys.exit(f"file not found: {zp}. Pass the real path of fidelity_zenodo.zip (for example ~/Downloads/fidelity_zenodo.zip).")
    if not zipfile.is_zipfile(zp):
        sys.exit(f"{zp} is not a readable zip file (an interrupted download? the expected size is 57.0 MB).")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    md5, sha = SA.hash_file(zp)
    partial = bool(a.limit)
    rows, unexpected, missing = [], [], set(STRAND)
    with zipfile.ZipFile(zp) as zf:
        infos = [i for i in zf.infolist() if not i.is_dir() and not SA.suspicious(i.filename) and not SA.macos_junk(i.filename)]
        refs = reference_check(zf, infos)
        for i in infos:
            p = Path(i.filename.replace("\\", "/"))
            if "processed_self" in p.parts and p.suffix.lower() in SA.FASTA_EXT:
                if p.stem not in STRAND:
                    unexpected.append(i.filename)
                    continue
                missing.discard(p.stem)
                total, kept, perfect = count_member(zf, i, CORRECT[STRAND[p.stem]], limit=a.limit or None)
                rows.append((p.stem, STRAND[p.stem], total, kept, perfect))
    rows.sort(key=lambda r: (r[1], r[0]))
    L = ["# TRACK_A (draft written by analysis/track_a_authors_filter.py)", "",
         "The authors' own filter (self_fid_slim.ipynb cells 1-2) applied to the processed FASTA files. No model, no per-read error matrix.",
         "PARTIAL: only the first %d records of each file were read." % a.limit if partial else "All records of every file were read.", "",
         f"- zip: `{zp.name}`, md5 `{md5}`, sha256 `{sha}`",
         f"- constants copied from the notebook: LEFT `{LEFT}` (line 80), RIGHT `{RIGHT}` (line 81), kept length {LENGTH} (line 104)",
         f"- notebook 'correct_sequence' equals the reference file in the archive: minus {refs['minus']}, plus {refs['plus']} (None = reference not found)", "",
         "| file | strand | reads | kept (both primer sites exact, 74 nt) | kept share | perfect | perfect / kept | perfect / all reads | registered prediction (C-70) | within rounding |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for stem, strand, total, kept, perfect in rows:
        pk = perfect / kept if kept else float("nan")
        pa = perfect / total if total else float("nan")
        pred = PREDICTION.get(stem)
        ok = "" if pred is None else ("yes" if abs(pk - pred) <= 0.0005 else "NO")
        L.append(f"| `{stem}` | {strand} | {total} | {kept} | {kept / total if total else float('nan'):.4f} | {perfect} | {pk:.4f} | {pa:.4f} | "
                 f"{'' if pred is None else pred} | {ok} |")
    if missing:
        L.append(f"\nExpected processed files NOT found in the archive: {sorted(missing)}")
    if unexpected:
        L.append(f"\nUnexpected files in processed_self (not analysed): {[repr(x) for x in unexpected]}")
    L += ["", "Reading guide (not interpretation): 'kept' reads are those with both primer sites exact and an extracted span of exactly 74 nt; "
          "the authors' perfect fraction is perfect / kept. Reads with a mismatch in a primer site, or an indel that changes the length, are dropped by the filter, "
          "so the denominator is not all reads. Nothing here says anything about triplet clustering."]
    path = out / ("TRACK_A_DRAFT_PARTIAL.md" if partial else "TRACK_A_DRAFT.md")
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
