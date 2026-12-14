"""Track A, second descriptive step: what are the extra 9 to 13 nucleotides around the 74-nt span of each read?

The authors' notebook cuts them off without saying what they are (C-68). If they are a random molecular tag (UMI),
independent molecules become identifiable and the plan's PATH 1 is possible (C-57); if they are a fixed index or
barcode, they are not. This script only DESCRIBES them. It fits no model, builds no error matrix and uses no read
beyond the ones the authors' own filter keeps (analysis/track_a_authors_filter.py).

For every kept read (both primer sites exact, span exactly 74 nt), 5' extra = seq[:start of LEFT], 3' extra =
seq[end of RIGHT:]. Per file and side it prints: length distribution, number of distinct strings, the five most
common strings, and the per-position base composition at the modal length.

Reading rule, REGISTERED BEFORE ANY RUN (ledger C-76), applied mechanically to the modal-length extras of each side:
  * 'few distinct' (index or barcode-like): at most 50 distinct strings;
  * 'diverse and near-uniform' (UMI-like, still to be checked against the library description): at least 5000
    distinct strings AND at every position each base between 15 % and 35 %;
  * 'undetermined' in every other case.
Diverse extras do not prove a UMI (they could be sequencing errors on a barcode, or random primer tails); that needs the
library description. A fixed or few-valued extra proves there is NO per-molecule tag in it.

Run on the machine that holds the downloaded zip (isolated mode):
    python3 -I analysis/extra_nt_profile.py ~/Downloads/fidelity_zenodo.zip [--limit N] [--out DIR]
Nothing is extracted or executed; the zip is read in place. Everything in the zip is untrusted data.
"""
import argparse
import sys
import zipfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis import track_a_authors_filter as TA  # noqa: E402

FEW_MAX = 50
DIVERSE_MIN = 5000
UNIFORM_LO, UNIFORM_HI = 0.15, 0.35


def split_read(seq):
    """Return (5' extra, 3' extra) for a read that the authors' filter keeps, else None (same rule as TA.authors_filter)."""
    if TA.LEFT in seq and TA.RIGHT in seq:
        li = seq.index(TA.LEFT)
        ri = seq.index(TA.RIGHT)
        if len(seq[li:ri + len(TA.RIGHT)]) == TA.LENGTH:
            return seq[:li], seq[ri + len(TA.RIGHT):]
    return None


def modal_length(counter):
    """Most common string length, weighted by read count (ties: the shorter one)."""
    lens = Counter()
    for st, c in counter.items():
        lens[len(st)] += c
    return (min(lens, key=lambda L: (-lens[L], L)) if lens else 0), lens


def composition(counter, length):
    """Per-position base shares over the strings of exactly `length`, weighted by read count."""
    cols = [Counter() for _ in range(length)]
    n = 0
    for st, c in counter.items():
        if len(st) != length:
            continue
        n += c
        for k, b in enumerate(st):
            cols[k][b] += c
    return [{b: (col[b] / n if n else 0.0) for b in "ACGT"} for col in cols]


def label(counter):
    """Mechanical reading rule on the modal-length strings of one side (see the module docstring)."""
    if not counter:
        return "no extra nucleotides"
    modal, _lens = modal_length(counter)
    if modal == 0:
        return "no extra nucleotides at the modal length"
    sub = Counter({st: c for st, c in counter.items() if len(st) == modal})
    distinct = len(sub)
    if distinct <= FEW_MAX:
        return f"few distinct (index or barcode-like): {distinct} distinct at modal length {modal}"
    comp = composition(sub, modal)
    uniform = all(UNIFORM_LO <= comp[k][b] <= UNIFORM_HI for k in range(modal) for b in "ACGT")
    if distinct >= DIVERSE_MIN and uniform:
        return f"diverse and near-uniform (UMI-like, to be checked): {distinct} distinct at modal length {modal}"
    return f"undetermined: {distinct} distinct at modal length {modal}, near-uniform positions: {uniform}"


def profile_member(zf, info, limit=None):
    pre, post, n = Counter(), Counter(), 0
    for _h, _n, seq in SA.fasta_records(zf, info, limit=limit):
        r = split_read(seq)
        if r is not None:
            n += 1
            pre[r[0]] += 1
            post[r[1]] += 1
    return n, pre, post


def side_lines(name, counter, n):
    modal, lens = modal_length(counter)
    L = [f"  - {name}: length distribution {sorted(lens.items(), key=lambda x: (-x[1], x[0]))[:6]}; distinct strings {len(counter)}",
         f"    five most common: {[(st, c, round(c / n, 4)) for st, c in counter.most_common(5)]}"]
    if modal:
        comp = composition(counter, modal)
        L.append("    per-position base composition at the modal length: "
                 + "; ".join(f"{k + 1}: " + " ".join(f"{b}{comp[k][b]:.2f}" for b in "ACGT") for k in range(modal)))
    L.append(f"    reading rule (registered before the run, C-76): **{label(counter)}**")
    return L


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("zip_path")
    ap.add_argument("--limit", type=int, default=0, help="only the first N records of each file (quick smoke test; output marked PARTIAL)")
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
    partial = bool(a.limit)
    L = ["# EXTRA_NT (draft written by analysis/extra_nt_profile.py)", "",
         "Descriptive profile of the nucleotides outside the 74-nt span of the reads that the authors' filter keeps. No model, no error matrix.",
         ("PARTIAL: only the first %d records of each file were read." % a.limit) if partial else "All records of every file were read.", "",
         f"Reading rule (registered before the run, C-76): few distinct = at most {FEW_MAX} distinct strings at the modal length; "
         f"diverse and near-uniform = at least {DIVERSE_MIN} distinct and every base between {UNIFORM_LO:.0%} and {UNIFORM_HI:.0%} at every position; otherwise undetermined.", ""]
    tops = []
    with zipfile.ZipFile(zp) as zf:
        infos = [i for i in zf.infolist() if not i.is_dir() and not SA.suspicious(i.filename) and not SA.macos_junk(i.filename)]
        found = []
        for i in infos:
            p = Path(i.filename.replace("\\", "/"))
            if "processed_self" in p.parts and p.suffix.lower() in SA.FASTA_EXT and p.stem in TA.STRAND:
                found.append((p.stem, i))
        for stem, info in sorted(found):
            n, pre, post = profile_member(zf, info, limit=a.limit or None)
            L.append(f"## `{stem}` ({TA.STRAND[stem]}), kept reads {n}")
            if n:
                L += side_lines("5' extra (before LEFT)", pre, n)
                L += side_lines("3' extra (after RIGHT)", post, n)
                tops.append((stem, pre.most_common(1)[0], post.most_common(1)[0]))
            L.append("")
    if tops:
        L += ["## Most common extra per file (do different files carry different fixed strings?)", "| file | 5' extra (count) | 3' extra (count) |", "|---|---|---|"]
        L += [f"| `{s}` | `{p[0]}` ({p[1]}) | `{q[0]}` ({q[1]}) |" for s, p, q in tops]
    missing = sorted(set(TA.STRAND) - {s for s, _ in found})
    if missing:
        L.append(f"\nExpected processed files NOT found in the archive: {missing}")
    path = out / ("EXTRA_NT_DRAFT_PARTIAL.md" if partial else "EXTRA_NT_DRAFT.md")
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
