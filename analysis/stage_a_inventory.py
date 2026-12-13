"""Stage A of gate 2: inventory of the Zenodo archive fidelity_zenodo.zip, without extracting it,
without running any notebook and without fitting any model.

Run on the machine that holds the downloaded zip (isolated mode keeps the zip's directory off the import path):
    python3 -I analysis/stage_a_inventory.py /path/to/fidelity_zenodo.zip [--count] [--out DIR]

What it does (standard library only, plus analysis/qt45_sequence_check for the references):
  * md5 and SHA256 of the zip; md5 compared with the value the Zenodo record page showed
    (80e57bd2dc2b5eed17f11abb6bb4c71a, read by Claude through a summariser, so a mismatch is a
    reason to look at the record page, not proof of corruption);
  * every member: name, size, CRC, SHA256 (streamed; nothing is written to disk);
  * FASTA members: first 3 records (header and length); with --count also the number of records and
    the length distribution (a descriptive inventory, not a result);
  * very small FASTA members (the reference sequences): the full sequence and the identity check of
    analysis/qt45_sequence_check against the base pairs named in the paper text;
  * notebooks: the code cells are copied as TEXT to OUT/notebooks/ so that they can be read; nothing is executed;
  * a draft DATA_INVENTORY_DRAFT.md in which every question that needs direct evidence (file to reaction,
    replicates, UMIs, duplicates, which paper number a file corresponds to) is marked NOT DETERMINED BY
    THIS SCRIPT. The script never guesses them from file names or headers.
Everything in the zip is untrusted data: member names are printed with repr(), absolute or '..' names
are flagged, and no member is ever extracted.
"""
import argparse
import hashlib
import json
import re
import statistics
import sys
import zipfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analysis import qt45_sequence_check as SC  # noqa: E402

EXPECTED_MD5 = "80e57bd2dc2b5eed17f11abb6bb4c71a"
FASTA_EXT = (".fasta", ".fa", ".fna")
MAX_TOTAL_UNCOMPRESSED = 8 * 1024 ** 3
SMALL_FASTA = 2048


def hash_file(path):
    m, s = hashlib.md5(), hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            m.update(chunk)
            s.update(chunk)
    return m.hexdigest(), s.hexdigest()


def hash_member(zf, info):
    s = hashlib.sha256()
    with zf.open(info) as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            s.update(chunk)
    return s.hexdigest()


def macos_junk(name):
    p = Path(name.replace("\\", "/"))
    return "__MACOSX" in p.parts or p.name.startswith("._") or p.name == ".DS_Store"


def suspicious(name):
    return name.startswith(("/", "\\")) or ".." in Path(name.replace("\\", "/")).parts or "\x00" in name


def fasta_records(zf, info, limit=None, lengths_only=False):
    """Yield (header, length[, sequence]) records, streaming. limit = stop after that many records."""
    header, length, seq, n = None, 0, [], 0
    with zf.open(info) as raw:
        for line in raw:
            line = line.decode("utf-8", "replace").rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, length, ("".join(seq) if not lengths_only else "")
                    n += 1
                    if limit and n >= limit:
                        return
                header, length, seq = line[1:], 0, []
            else:
                t = line.strip()
                length += len(t)
                if not lengths_only:
                    seq.append(t)
        if header is not None and not (limit and n >= limit):
            yield header, length, ("".join(seq) if not lengths_only else "")


def clean_rna(seq):
    return seq.upper().replace("T", "U")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("zip_path")
    ap.add_argument("--count", action="store_true", help="also count records and summarise lengths of every FASTA")
    ap.add_argument("--out", default="analysis/results")
    ap.add_argument("--md5", default=EXPECTED_MD5)
    a = ap.parse_args(argv)
    zp = Path(a.zip_path).expanduser()
    if zp.is_dir():
        sys.exit(f"{zp} is a folder, not a zip. If your browser unpacked the download automatically (Safari does by default), "
                 "download again with automatic opening switched off, or with curl, and pass the .zip file.")
    if not zp.exists():
        sys.exit(f"file not found: {zp}\nDownload fidelity_zenodo.zip from the Zenodo record first, then pass its real path "
                 "(for example ~/Downloads/fidelity_zenodo.zip). Any placeholder path in instructions (such as /path/to/...) must be replaced by the real one.")
    if not zipfile.is_zipfile(zp):
        sys.exit(f"{zp} is not a readable zip file (an interrupted download? compare its size with 57.0 MB).")
    out = Path(a.out)
    (out / "notebooks").mkdir(parents=True, exist_ok=True)
    md5, sha = hash_file(zp)
    L = ["# DATA_INVENTORY (draft written by analysis/stage_a_inventory.py)", "",
         "Stage A inventory. Facts below were computed from the archive; nothing was extracted, executed or fitted.", "",
         "## Archive", f"- file: `{zp.name}`", f"- md5: `{md5}` ({'MATCHES' if md5 == a.md5 else 'DIFFERS FROM'} the expected `{a.md5}`)",
         f"- sha256: `{sha}`"]
    with zipfile.ZipFile(zp) as zf:
        infos = [i for i in zf.infolist() if not i.is_dir()]
        total = sum(i.file_size for i in infos)
        if total > MAX_TOTAL_UNCOMPRESSED:
            sys.exit(f"refusing: uncompressed size {total} exceeds {MAX_TOTAL_UNCOMPRESSED}")
        L += [f"- members: {len(infos)}; uncompressed total {total / 1e6:.1f} MB", "", "## Members",
              "| name | bytes | compressed | CRC32 | sha256 | flag |", "|---|---|---|---|---|---|"]
        for i in infos:
            flag = "SUSPICIOUS NAME" if suspicious(i.filename) else ""
            L.append(f"| `{i.filename!r}` | {i.file_size} | {i.compress_size} | {i.CRC:08x} | `{hash_member(zf, i)}` | {flag} |")
        junk = [i for i in infos if macos_junk(i.filename)]
        if junk:
            L.insert(L.index("## Members"), f"- ignored below: {len(junk)} macOS metadata members (__MACOSX/, ._*, .DS_Store); they are still listed in the table.")
        fastas = [i for i in infos if i.filename.lower().endswith(FASTA_EXT) and not suspicious(i.filename) and not macos_junk(i.filename)]
        L += ["", "## FASTA members (headers are printed, not interpreted)"]
        refs = []
        for i in fastas:
            L.append(f"### `{i.filename!r}` ({i.file_size} bytes)")
            recs = list(fasta_records(zf, i, limit=3))
            for h, n, _ in recs:
                L.append(f"- first records: header `{h[:120]!r}`, length {n}")
            if not recs:
                L.append("- no FASTA records found")
            if a.count:
                lens = [n for _, n, _ in fasta_records(zf, i, lengths_only=True)]
                if lens:
                    top = Counter(lens).most_common(5)
                    L.append(f"- records: {len(lens)}; length min/median/max = {min(lens)}/{statistics.median(lens)}/{max(lens)}; "
                             f"most common lengths (length: count) {top}")
            if i.file_size <= SMALL_FASTA:
                refs.append(i)
        L += ["", "## Small FASTA files (candidate references): full sequence and best 45-nt window",
              "References are longer than the 45-nt ribozyme (constant flanks), so every 45-nt window of both strands is scored by how many of the "
              "14 base identities named in the paper text (PAPER_CONSTRAINTS) it reproduces at natural numbering inside the window; the best window "
              "is compared with the best window of 1000 composition-preserving shuffles. A file that is not a QT45 reference (for example a hammerhead) scores low, as expected."]
        for i in refs:
            for h, n, seq in fasta_records(zf, i):
                s = clean_rna(seq)
                L.append(f"- `{i.filename!r}` `{h[:80]!r}`: length {n}, sequence `{s}`")
                if 45 <= len(s) <= 120:
                    r = SC.scan_windows(s, L=45, n_null=1000, seed=0)
                    sc, strand, off = r["best"]
                    L.append(f"  - best window: {sc} of {r['constraints']} identities, strand {strand}, 0-based offset {off}, window `{r['window']}`; "
                             f"runner-up window {r['runner_up']}; shuffled-null 95th percentile {r['null_q95']}; Monte-Carlo p = (1+k)/(n+1) = {r['p_mc']:.4f} with n = {r['n_null']} shuffles (never 0; read it as 'fewer than about 1 in n', not as a probability of zero)")
                    tl = SC.tile_window(r["window"])
                    if tl:
                        L.append(f"  - hexamer AUUGAU sits at window positions 22-27; triplets before {tl[0]}, after {tl[2]} (an inference from the tiling)")
        L += ["", "## Notebooks (code copied as text, NOT executed)"]
        for i in infos:
            if i.filename.lower().endswith(".ipynb") and not suspicious(i.filename) and not macos_junk(i.filename):
                try:
                    nb = json.loads(zf.read(i).decode("utf-8", "replace"))
                    cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
                    safe = re.sub(r"[^A-Za-z0-9._-]", "_", Path(i.filename).name)
                    dump = out / "notebooks" / (safe + ".code.txt")
                    dump.write_text("\n\n# ---- cell ----\n".join("".join(c.get("source", [])) for c in cells), encoding="utf-8")
                    L.append(f"- `{i.filename!r}`: {len(cells)} code cells written to `{dump}`")
                except (ValueError, KeyError) as e:
                    L.append(f"- `{i.filename!r}`: could not be parsed ({type(e).__name__})")
    L += ["", "## Questions that need direct evidence (NOT DETERMINED BY THIS SCRIPT)",
          "Fill each from the notebook, a README or the paper, with a quote and a locator; write `not determinable` if there is none.",
          "- which file belongs to which reaction (strand, which ribozyme made it, which triplet set): NOT DETERMINED",
          "- which of the paper's numbers (92.6, 94.1, 10.9, 43.4 %) each file corresponds to, if any: NOT DETERMINED",
          "- number of independent library replicates: NOT DETERMINED",
          "- whether each FASTA record is one read: NOT DETERMINED",
          "- whether any header field is a UMI or molecule id: NOT DETERMINED (never guessed from names or headers)",
          "- whether duplicates of one molecule can be identified: NOT DETERMINED",
          "- what the notebook already applies to the processed files (cleaning, reverse complement, selection, alignment, pileup): read the code dump",
          "- the quality filter (Q30) and FASTQ-to-FASTA conversion as stated by the notebook or README: quote it", ""]
    path = out / "DATA_INVENTORY_DRAFT.md"
    path.write_text("\n".join(L), encoding="utf-8")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
