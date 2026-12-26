"""Track B, step 3 of the read pipeline (PREREG sections 4 to 7 and 9): tables, statistics and report.

    python3 -I analysis/track_b_03_report.py ARCHIVE.zip --registration DIR --sets DIR --out NEWDIR [--jobs N]

The folders are those written by steps 0 and 2 on the same archive. NEWDIR must not exist and receives
  tables.tsv       the descriptive tables of section 4, written before any statistic is computed
  statistics.json  sections 5 (within-triplet statistic), 6 (recurrent haplotypes), 7 (collapsed sets), 9 (robustness)
  report.md        the same numbers for a reader
  run_report.json  everything that may differ between runs
Which record belongs to which set is read from step 2 and never decided again here. --tables-only stops after the
tables. A value of B below the registered one makes a test run, and every output says so.
Needs numpy. With -I a package installed with "pip install --user" is not seen: use a virtual environment.
NOT TO BE RUN ON THE REAL ARCHIVE before the PREREG is frozen.
"""
import argparse
import datetime
import hashlib
import json
import math
import multiprocessing
import platform
import sys
import zipfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analysis import alignment_signature as A  # noqa: E402
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis import track_b_00_register as R  # noqa: E402
from analysis import track_b_01_align as AL  # noqa: E402
from analysis import track_b_02_sets as S  # noqa: E402
from analysis import within_triplet_test as W  # noqa: E402
from analysis.track_a_authors_filter import CORRECT, LENGTH, authors_filter  # noqa: E402
from analysis.track_b_io import new_folder, write_durably  # noqa: E402

SCHEMA = "track_b_report/2"
LO, HI = R.WINDOW                      # the 45 window positions of the 74-nt reference, numbered 1 to 45 in every output
POSITIONS = HI - LO
MATRIX_SETS = ("S0-direct", "S0-direct-norepeat", "S0-model", "S0-anchor", "S0-save1", "S1", "S1-anchor")
S0_RULE_SETS = (("s0_model", "S0-model"), ("s0_anchor", "S0-anchor"), ("s0_save1", "S0-save1"))
S1_RULE_SETS = (("s1", "S1"), ("s1_anchor", "S1-anchor"))
S2_SETS = ("S2", "S2-nomerge")
# [OPEN-7] the registered strict rule and the coordinate-anchored one are reported together; both get the B of a
# primary set and the second seeds, so that the choice between them changes no number
PRIMARY_SETS = ("S0-model", "S0-anchor")
GROUPS = ("1", "2", "3+")
REGISTERED_B = dict(null=1000, recurrence_primary=10000, recurrence_other=1000)
SEEDS = dict(null=1, null_second=11, recurrence=2, recurrence_second=12)
PSEUDOCOUNTS = (0.1, 1.0)
WINDOW_VARIANTS = (("main", "n_class_window"), ("internal", "n_class_window_internal"),
                   ("start", "n_class_window_start"), ("end", "n_class_window_end"),
                   ("start_only", "n_class_window_start_only"), ("end_only", "n_class_window_end_only"))
TABLE_COLUMNS = ("file", "strand", "set", "table", "key", "value")
SCRIPTS = S.SCRIPTS + ("analysis/track_b_03_report.py", "analysis/within_triplet_test.py")
SHARED_WITH_STEP_2 = ("analysis/track_b_02_sets.py", "analysis/track_b_01_align.py", "analysis/alignment_signature.py",
                      "analysis/track_a_authors_filter.py")
BASE_CODE = np.zeros(256, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    BASE_CODE[_b] = _i + 1
POWERS = 5 ** np.arange(27, dtype=np.int64)


def num(x):
    """A finite float, or None (NOT ESTIMABLE): JSON has no NaN."""
    return None if x is None or not math.isfinite(x) else float(x)


# ---- error matrices ----
def error_codes(spans: bytes, strand: str) -> np.ndarray:
    """`spans` is a concatenation of 74-letter spans in the orientation of the reference. Returns reads x 45:
    0 where the read has the reference base, else 1 to 4 for the read's A, C, G or T."""
    window = np.frombuffer(spans, dtype=np.uint8).reshape(-1, LENGTH)[:, LO:HI]
    codes = BASE_CODE[window]
    codes[window == np.frombuffer(CORRECT[strand][LO:HI].encode(), dtype=np.uint8)] = 0
    return codes


def triplet_view(codes, strand):
    """(matrix of the triplet statistics, blocks, segments, hexamer matrix or None) of PREREG section 5."""
    X = codes > 0
    if strand == "plus":
        Xt, Xh = W.plus_matrix(X)
        return Xt, W.PLUS39_BLOCKS, W.PLUS39_SEGMENTS, Xh
    return X, W.MINUS_BLOCKS, None, None


def haplotype_keys(codes):
    """Two integers per read that write its 45 codes in base 5: equal exactly when the haplotypes are equal."""
    hi = codes[:, :27].astype(np.int64) @ POWERS
    lo = codes[:, 27:].astype(np.int64) @ POWERS[:POSITIONS - 27]
    return np.stack([hi, lo], axis=1)


def multiplicities(codes):
    """How many reads carry each distinct haplotype of `codes`."""
    if not len(codes):
        return np.zeros(0, dtype=int)
    keys = haplotype_keys(codes)
    keys = keys[np.lexsort((keys[:, 1], keys[:, 0]))]
    first = np.ones(len(keys), dtype=bool)
    first[1:] = (keys[1:] != keys[:-1]).any(axis=1)
    return np.diff(np.append(np.flatnonzero(first), len(keys)))


def haplotype_groups(codes):
    """PREREG section 6, observed: for reads with exactly 1, exactly 2 and at least 3 errors."""
    k = (codes > 0).sum(axis=1)
    out = {}
    for name, mask in zip(GROUPS, (k == 1, k == 2, k >= 3)):
        m = multiplicities(codes[mask])
        sizes, counts = np.unique(m, return_counts=True)
        out[name] = dict(reads=int(mask.sum()), distinct=int(len(m)), largest=int(m.max()) if len(m) else 0,
                         reads_in_repeated=int(m[m >= 2].sum()),
                         multiplicity={str(int(s)): int(c) for s, c in zip(sizes, counts)})
    return out


def matrix_tables(codes, strand):
    """The rows (table, key, value) of one matrix set; a row with the value 0 is left out, except reads/all."""
    X = codes > 0
    k = X.sum(axis=1)
    reference = CORRECT[strand][LO:HI]
    rows = [("reads", "all", len(codes))]
    rows += [("position_errors", str(j + 1), int(X[:, j].sum())) for j in range(POSITIONS)]
    rows += [("substitution", f"{j + 1}:{reference[j]}>{base}", int((codes[:, j] == b + 1).sum()))
             for j in range(POSITIONS) for b, base in enumerate("ACGT") if base != reference[j]]
    rows += [("errors_per_read", name, int(mask.sum()))
             for name, mask in (("0", k == 0), ("1", k == 1), ("2", k == 2), ("3+", k >= 3))]
    Xt, blocks, _, Xh = triplet_view(codes, strand)
    for t, block in enumerate(blocks, 1):
        in_block = Xt[:, block].sum(axis=1)
        rows += [("triplet_errors", f"{t}:{n}", int((in_block == n).sum())) for n in range(4)]
    if Xh is not None:
        rows += [("hexamer_errors", str(n), int((Xh.sum(axis=1) == n).sum())) for n in range(7)]
    for group, h in haplotype_groups(codes).items():
        rows += [("haplotype", f"{group}:{name}", h[name]) for name in ("distinct", "largest", "reads_in_repeated")]
        rows += [("haplotype_multiplicity", f"{group}:{m}", c) for m, c in h["multiplicity"].items()]
    return [r for r in rows if r[2] or r[:2] == ("reads", "all")]


# ---- S2: descriptive only (PREREG sections 3 and 4) ----
@lru_cache(maxsize=1 << 18)
def s2_read(reference: str, span: str):
    """What S2 reports about one span with at most 64 optimal alignments. Only quantities that are the same in every
    alignment of the read's class, and the bounds. "class" is None when the optima form more than one class."""
    a = AL.align(reference, span)
    if a.n_opt == 1:
        ops = ("".join("=" if x == y else "X" for x, y in zip(reference, span)) if a.gap_free
               else A.optimal_alignments(reference, span)[0])
        usable_window = {name: True for name, _ in WINDOW_VARIANTS}
    else:
        c = A.classify(reference, span, window=A.WINDOW)
        usable_window = {name: c[key] == 1 for name, key in WINDOW_VARIANTS}
        if not a.one_class:
            return dict(window=usable_window, usable=False, nomerge=False, read=None)
        ops = A.representative(A.shift_classes(reference, span, A.optimal_alignments(reference, span))[0])
    ev = A.events(reference, span, ops)
    # substitutions, inserted and deleted bases are the same in every member of a class: a move of a gap block
    # passes a match column only, never a mismatch, and neither a move nor a merge changes a block's length
    subs = tuple((i - LO + 1, f"{reference[i]}>{base}") for kind, i, base in ev if kind == "X" and LO <= i < HI)
    totals = (sum(kind == "X" for kind, _, _ in ev), sum(len(b) for kind, _, b in ev if kind == "I"),
              sum(len(b) for kind, _, b in ev if kind == "D"))
    boundary = A.window_boundary(reference, span)
    deleted_any, deleted_all = A.window_deletions(reference, span)
    read = dict(substitutions=subs, totals=totals, blocks_events=A.blocks_and_events(reference, span, ops),
                deletion_any=tuple(sorted(q + 1 for q in deleted_any)),
                deletion_all=tuple(sorted(q + 1 for q in deleted_all)),
                boundary={k: bool(boundary[k]) for k in ("boundary_sensitive", "touch_any", "touch_all")})
    return dict(window=usable_window, usable=True, nomerge=a.one_class_nomerge, read=read)


class S2Tally:
    def __init__(self, strand):
        self.reference = CORRECT[strand]
        self.sets = {name: Counter() for name in S2_SETS}
        self.candidates, self.overflow, self.merge_only = 0, 0, 0
        self.window = Counter()

    def add(self, span: str, membership: str):
        self.candidates += 1
        if membership == "overflow":
            self.overflow += 1
            return
        info = s2_read(self.reference, span)
        self.window.update(name for name, ok in info["window"].items() if ok)
        if info["usable"] != (membership == "in"):
            raise R.Fatal("step 2 and step 3 disagree on the alignment classes of a read; rebuild the sets")
        if not info["usable"]:
            return
        self.merge_only += not info["nomerge"]
        read = info["read"]
        for name in S2_SETS:
            if name == "S2-nomerge" and not info["nomerge"]:
                continue
            t = self.sets[name]
            t["reads", "all"] += 1
            t["span_length", str(len(span))] += 1
            for position, change in read["substitutions"]:
                t["position_substitutions", str(position)] += 1
                t["substitution", f"{position}:{change}"] += 1
            for table, n in zip(("substitutions_per_read", "inserted_bases_per_read", "deleted_bases_per_read"),
                                read["totals"]):
                t[table, str(n)] += 1
            t["representative_blocks_events", "{}:{}".format(*read["blocks_events"])] += 1
            for table in ("deletion_any", "deletion_all"):
                for position in read[table]:
                    t[table, str(position)] += 1
            for key, flag in read["boundary"].items():
                t["window_boundary", key] += flag

    def rows(self):
        def ordered(item):
            (table, key), _ = item
            head = key.split(":")[0]
            return table, int(head) if head.isdigit() else -1, key

        for name in S2_SETS:
            t = self.sets[name]
            yield name, "reads", "all", t["reads", "all"]
            for (table, key), value in sorted(t.items(), key=ordered):
                if value and table != "reads":
                    yield name, table, key, value
        yield "S2-candidates", "reads", "all", self.candidates
        if self.overflow:
            yield "S2-candidates", "overflow", "all", self.overflow
        for name, _ in WINDOW_VARIANTS:
            if self.window[name]:
                yield "S2-candidates", "window_usable", name, self.window[name]
        if self.merge_only:
            yield "S2-candidates", "usable_only_by_merge_moves", "all", self.merge_only


# ---- statistics ----
def frame_ratios(codes, strand):
    """R0, R1, R2 of section 5 (PREREG section 7 recomputes them on collapsed sets)."""
    Xt, _, segments, _ = triplet_view(codes, strand)
    if not len(Xt):
        return dict(N=0, R0=None, R1=None, R2=None)
    scan = W.frame_scan(Xt, segments=segments)
    return dict(N=len(Xt), **{f"R{s}": num(scan[s]["ratio"]) for s in (0, 1, 2)})


def nulls(Xt, blocks, B, seed):
    out = {}
    for name, refit in (("null_refit", True), ("null_fixed", False)):
        c = W.cross_structure(Xt, blocks, B=B, seed=seed, refit=refit)
        out[name] = {k: (num(c[k]) if isinstance(c[k], float) else c[k])
                     for k in ("null_mean", "null_sd", "null_p975", "ratio_to_null", "n_null_at_or_above", "B", "seed")}
    return out


def within_triplet(codes, strand, B, seed):
    """PREREG section 5 for one matrix set. No label."""
    Xt, blocks, segments, Xh = triplet_view(codes, strand)
    two = int((Xt.sum(axis=1) >= 2).sum()) if len(Xt) else 0
    out = dict(N=len(Xt), reads_2plus=two, observed=None, expected=None, R0=None, R1=None, R2=None, R0_null_se=None,
               R1_null_se=None, R2_null_se=None, E=None, D=None, n_pairs=None, n_zero_O=None, n_zero_E=None, G=None,
               null_refit=None, null_fixed=None)
    if len(Xt):
        scan = W.frame_scan(Xt, segments=segments)
        out.update(observed=scan[0]["observed"], expected=scan[0]["expected"])
        for s in (0, 1, 2):
            out[f"R{s}"], out[f"R{s}_null_se"] = num(scan[s]["ratio"]), num(scan[s]["ratio_null_se"])
        if None not in (out["R0"], out["R1"], out["R2"]):
            out["E"] = num(W.contrast_E(scan))
    if two:                       # otherwise D and its null are NOT ESTIMABLE: no pair of errors can be counted
        spread = W.cross_spread(Xt, blocks)
        out.update(D=num(spread["D"]), n_pairs=spread["n_pairs"], n_zero_O=spread["n_zero_O"],
                   n_zero_E=spread["n_zero_E"])
        if out["D"] is not None and out["R0"] is not None and out["R0"] > 1:
            out["G"] = out["D"] / (out["R0"] - 1)
        if B:
            out.update(nulls(Xt, blocks, B, seed))
    if Xh is not None and len(Xh):
        h = W.hexamer_report(Xh)
        out["hexamer"] = dict(N=h["n_reads"], rate=[float(x) for x in h["rate"]],
                              observed_counts=[int(x) for x in h["observed_counts"]],
                              expected_counts=[float(x) for x in h["expected_counts"]], var_ratio=num(h["var_ratio"]),
                              pair_ratios={f"{i + 1},{j + 1}": num(v) for (i, j), v in h["pair_ratios"].items()})
    return out


def substitution_shares(codes, strand):
    """45 x 4: share of each read base among the errors at a position. A position without any error gets the three
    other bases in equal parts (it is drawn only because section 5 clips its rate to 1e-6)."""
    counts = np.stack([(codes == b).sum(axis=0) for b in (1, 2, 3, 4)], axis=1).astype(float)
    for j, ref in enumerate(CORRECT[strand][LO:HI]):
        if not counts[j].sum():
            counts[j] = [base != ref for base in "ACGT"]
    return counts / counts.sum(axis=1, keepdims=True)


def recurrence(codes, strand, B, seed):
    """PREREG section 6: reads in haplotypes of multiplicity at least 2 among reads with at least 3 errors, against
    B draws in which each of these reads keeps its number of errors (positions from the exact conditional law with
    the pooled rates of the whole set, read bases from the substitution shares of each position)."""
    k = (codes > 0).sum(axis=1)
    many = k >= 3
    m = multiplicities(codes[many])
    out = dict(reads=int(many.sum()), observed=int(m[m >= 2].sum()), null_mean=None, ratio=None, p2_5=None,
               p97_5=None, B=B, seed=seed)
    if not many.any() or not B:
        return out
    weights = W.position_weights(codes > 0)
    shares = substitution_shares(codes, strand)
    cumulative = np.cumsum(shares, axis=1)
    for j in range(POSITIONS):                                  # the last base with a share closes the interval at 1
        cumulative[j, np.flatnonzero(shares[j])[-1]:] = 1.0
    rng = np.random.default_rng(seed)
    errors = k[many]
    values = np.empty(B)
    for draw in range(B):
        where = W.sample_conditional_bernoulli(weights, errors, rng)
        if not (where.sum(axis=1) == errors).all():
            raise ValueError("the conditional sampler lost an error (numerical underflow)")
        fake = np.zeros(where.shape, dtype=np.uint8)
        for j in range(POSITIONS):
            rows = np.flatnonzero(where[:, j])
            fake[rows, j] = np.searchsorted(cumulative[j], rng.random(len(rows)), side="right") + 1
        m = multiplicities(fake)
        values[draw] = m[m >= 2].sum()
    mean = float(values.mean())
    out.update(null_mean=mean, ratio=out["observed"] / mean if mean > 0 else None,
               p2_5=float(np.quantile(values, 0.025)), p97_5=float(np.quantile(values, 0.975)))
    return out


def collapsed(codes, min_errors):
    """PREREG section 7: every haplotype with at least `min_errors` errors counted once, other reads as they are."""
    many = (codes > 0).sum(axis=1) >= min_errors
    if not many.any():
        return codes
    return np.concatenate([codes[~many], np.unique(codes[many], axis=0)])


def set_statistics(codes, strand, name, B):
    """Sections 5, 6, 7 and 9 for one matrix set of one file."""
    primary = name in PRIMARY_SETS
    out = dict(within_triplet=within_triplet(codes, strand, B["null"], SEEDS["null"]),
               recurrence=recurrence(codes, strand, B["recurrence_primary" if primary else "recurrence_other"],
                                     SEEDS["recurrence"]),
               collapsed={"A_3plus": frame_ratios(collapsed(codes, 3), strand),
                          "B_1plus": frame_ratios(collapsed(codes, 1), strand)})
    Xt, blocks, _, Xh = triplet_view(codes, strand)
    robustness = {}
    two = out["within_triplet"]["reads_2plus"]
    if two:
        robustness["D_pseudocount"] = {str(p): num(W.cross_spread(Xt, blocks, pseudo=p)["D"]) for p in PSEUDOCOUNTS}
    if Xh is not None and len(codes):
        X45 = codes > 0
        scan = W.frame_scan(X45)
        robustness["hexamer_as_two_triplets"] = dict(
            **{f"R{s}": num(scan[s]["ratio"]) for s in (0, 1, 2)},
            D=num(W.cross_spread(X45, W.MINUS_BLOCKS)["D"]) if (X45.sum(axis=1) >= 2).any() else None)
    if primary:
        if two and B["null"]:
            robustness["second_seed_null"] = nulls(Xt, blocks, B["null"], SEEDS["null_second"])
        robustness["second_seed_recurrence"] = recurrence(codes, strand, B["recurrence_other"],
                                                          SEEDS["recurrence_second"])
    out["robustness"] = robustness
    return out


def _task(job):
    path, strand, name, B = job
    return set_statistics(np.load(path, allow_pickle=False), strand, name, B)


# ---- the run ----
def read_inputs(zip_path, registration, sets_dir):
    """Check that the archive, the registration and the sets belong together. Returns (manifest, sets, hashes)."""
    manifest_bytes = (registration / "manifest.json").read_bytes()
    sets_bytes = (sets_dir / "sets.json").read_bytes()
    manifest, sets = json.loads(manifest_bytes), json.loads(sets_bytes)
    if manifest.get("schema") != R.SCHEMA or sets.get("schema") != S.SCHEMA:
        raise R.Fatal("a folder was written by another version of step 0 or step 2")
    if sets["manifest_sha256"] != hashlib.sha256(manifest_bytes).hexdigest():
        raise R.Fatal("the sets were built from another registration")
    if not SA.hash_file(zip_path)[1] == manifest["archive"]["sha256"] == sets["archive_sha256"]:
        raise R.Fatal("this archive is not the one that was registered and divided into sets (sha256 differs)")
    if SA.hash_file(sets_dir / "memberships.tsv")[1] != sets["memberships"]["sha256"]:
        raise R.Fatal("memberships.tsv is not the file that sets.json describes")
    built = json.loads((sets_dir / "run_report.json").read_bytes())["script_sha256"]
    changed = [p for p in SHARED_WITH_STEP_2 if built.get(p) != SA.hash_file(ROOT / p)[1]]
    if changed:
        raise R.Fatal(f"the sets were built with other code ({', '.join(changed)}); rebuild them")
    hashes = dict(manifest_sha256=sets["manifest_sha256"], sets_sha256=hashlib.sha256(sets_bytes).hexdigest(),
                  memberships_sha256=sets["memberships"]["sha256"])
    return manifest, sets, hashes


def matrix_spans(record, m):
    """(set, span) for every matrix set the record is in; `m` is its line of memberships.tsv."""
    out = []
    if m["s0_direct"] == "in":
        span = authors_filter(record)
        out.append(("S0-direct", span))
        if m["d2_repeat"] != "1":
            out.append(("S0-direct-norepeat", span))
        out += [(name, span) for column, name in S0_RULE_SETS if m[column] == "in"]
    tolerant = [name for column, name in S1_RULE_SETS if m[column] == "in"]
    if tolerant:
        span = S.s1_product(record)
        out += [(name, span) for name in tolerant]
    return out


def read_sets_of_file(zf, info, entry, table, expected):
    """The spans of every matrix set and the S2 tally of one file, record by record, with the memberships of step 2."""
    strand = expected["strand"]
    spans = {name: bytearray() for name in MATRIX_SETS}
    s2 = S2Tally(strand)
    stats = dict(empty_lines=0, lines_with_cr=0)
    count = 0
    with zf.open(info) as stream:
        for count, (_header, sequence) in enumerate(R.records(stream, stats), 1):
            row = table.readline().decode("ascii").rstrip("\n").split("\t")
            m = dict(zip(S.COLUMNS, row))
            if len(row) != len(S.COLUMNS) or (m["member"], m["record"]) != (str(entry), str(count)):
                raise R.Fatal(f"memberships.tsv does not follow the archive at record {count} of member {entry}")
            record = sequence.decode("latin-1")
            for name, span in matrix_spans(record, m):
                if span is None or len(span) != LENGTH:
                    raise R.Fatal(f"record {count} of member {entry} is in {name} without a span of {LENGTH}")
                spans[name] += span.encode("ascii")
            if m["s2"] in ("in", "several_classes", "overflow"):
                s2.add(S.s2_product(record), m["s2"])
    # reconcile with the counts of step 2
    sizes = {name: len(spans[name]) // LENGTH for name in MATRIX_SETS}
    wanted = {"S0-direct": expected["s0_direct_in_with_d2_repeat"],
              "S0-direct-norepeat": expected["s0_direct_in_without_d2_repeat"],
              **{name: expected["sets"][column].get("in", 0) for column, name in S0_RULE_SETS + S1_RULE_SETS}}
    if count != expected["d1"] or sizes != wanted or \
            s2.sets["S2"]["reads", "all"] != expected["sets"]["s2"].get("in", 0) or \
            s2.sets["S2-nomerge"]["reads", "all"] != expected["sets"]["s2_nomerge"].get("in", 0):
        raise R.Fatal(f"member {entry}: the reads found do not add up to the counts of step 2")
    return spans, s2


def count_rows(f):
    """Rows of the denominators and reasons, copied from sets.json."""
    yield "D1", "reads", "all", f["d1"]
    for code, n in f["status"].items():
        if n:
            yield "D1", "status", code, n
    for code, pairs in f["record_length_by_status"].items():
        for length, n in pairs:
            yield "D1", "record_length", f"{code}:{length}", n
    for name, total, by_code in (("D2", f["d2"], f["d2_by_status"]), ("S3", f["s3"], f["s3_by_status"])):
        yield name, "reads", "all", total
        for code, n in by_code.items():
            if n:
                yield name, "status", code, n
    for key, label in (("s0_direct", "S0-direct"),) + S0_RULE_SETS + S1_RULE_SETS + (("s2", "S2"),
                                                                                    ("s2_nomerge", "S2-nomerge")):
        for reason, n in f["sets"][key].items():
            yield label, "membership", reason, n
    for key, label in (("s0_anchor", "S0-anchor"), ("s1_anchor", "S1-anchor")):
        yield label, "gap_tied", "all", f["gap_tied"][key]
    for key, n in f["s0_model_and_s1"].items():
        yield "S0-model+S1", "overlap", key, n
    for key, label in (("s1", "S1"), ("s2", "S2")):
        for code, n in f["outside_d2_by_status"][key].items():
            yield label, "outside_d2_by_status", code, n
    for length, n in f["span_length_of_status_7"]:
        yield "D1", "span_length_of_status_7", str(length), n


def fmt(x, digits=3):
    if x is None:
        return "NOT ESTIMABLE"
    return str(x) if isinstance(x, int) else f"{x:.{digits}f}"


def share(n, total):
    return f"{n} ({100 * n / total:.1f} %)" if total else str(n)


def report_text(sets, s2, statistics, B, registered, tables_only):
    L = ["# Track B, gate 2: read-level report", ""]
    if tables_only:
        L += ["**Tables only: no statistic was computed.**", ""]
    elif not registered:
        L += [f"**TEST RUN, NOT A RESULT:** B below the registered value ({B}).", ""]
    L += ["Every number describes reads. Independent molecules cannot be identified, so nothing here is evidence about "
          "molecules, and no statement about a mechanism follows. No pattern label is used and no p-value.",
          f"The full tables are in `tables.tsv`. Archive sha256 `{sets['archive_sha256']}`.", "",
          "## Reads per file and set", "", "Each share is of D1, the records of the file.", "",
          "| file | D1 | D2 | S0-direct | without D2-repeat | S0-model | S0-anchor | S0-save1 | S1 | S1-anchor | S2 "
          "| S2 no-merge |",
          "|---|" + "---:|" * 11]
    for name, f in sets["files"].items():
        s = f["sets"]
        cells = [f["d2"], f["s0_direct_in_with_d2_repeat"], f["s0_direct_in_without_d2_repeat"]]
        cells += [s[key].get("in", 0) for key in ("s0_model", "s0_anchor", "s0_save1", "s1", "s1_anchor", "s2",
                                                  "s2_nomerge")]
        L.append(f"| {name} | {f['d1']} | " + " | ".join(share(n, f["d1"]) for n in cells) + " |")
    L += ["", "S0-model and S1 keep a read only if every optimal alignment is the position-by-position one. S0-anchor "
              "and S1-anchor also keep a read whose gapped optima only tie with it; the position-by-position alignment "
              "is then a choice of coordinates, not a finding about the molecule. S0-save1 also keeps the reads in "
              "which a gap saves one unit. The choice of a primary set is open (PREREG, OPEN-7).", "",
          "D2 reads that are not in S0-direct (invalid records) or not in the sets built on it, by reason, and the "
          "reads of the anchored sets that have a tied gapped alignment:", "",
          "| file | invalid record | primer repeat | S0-model: indel or ambiguous | S0-model: overflow | S0-anchor: "
          "gap cheaper | S0-save1: cheaper by 2+ | gap-tied in S0-anchor | gap-tied in S1-anchor |",
          "|---|" + "---:|" * 8]
    for name, f in sets["files"].items():
        s, tied = f["sets"], f["gap_tied"]
        L.append(f"| {name} | {f['d2_by_status']['1']} | {s['s0_model'].get('primer_repeat', 0)} | "
                 f"{s['s0_model'].get('internal_indel_or_ambiguous', 0)} | {s['s0_model'].get('overflow', 0)} | "
                 f"{s['s0_anchor'].get('gap_cheaper', 0)} | {s['s0_save1'].get('gap_cheaper_by_2_or_more', 0)} | "
                 f"{share(tied['s0_anchor'], s['s0_anchor'].get('in', 0))} | "
                 f"{share(tied['s1_anchor'], s['s1_anchor'].get('in', 0))} |")
    if s2:
        L += ["", "## S2, indel-tolerant (description only, in no statistic)", "",
              "Usable: all optimal alignments form one class. Window only: the optima agree on the events at the window "
              "positions, whatever they do elsewhere.", "",
              "| file | reach the aligner | overflow | usable | usable only by merge moves | window only | "
              "boundary-sensitive | window event in some alignment | in every alignment |", "|---|" + "---:|" * 8]
        for name, tally in s2.items():
            t = tally.sets["S2"]
            L.append(f"| {name} | " + " | ".join(str(n) for n in (
                tally.candidates, tally.overflow, t["reads", "all"], tally.merge_only, tally.window["main"],
                t["window_boundary", "boundary_sensitive"], t["window_boundary", "touch_any"],
                t["window_boundary", "touch_all"])) + " |")
    if statistics:
        L += ["", "## Within-triplet statistic (section 5)", "",
              "Null standard errors and nulls treat reads as independent. D is a number, not a test.", "",
              "| file | set | N | reads with 2+ errors | R0 | R1 | R2 | E | D | D / refit null | D / fixed null | G |",
              "|---|---|" + "---:|" * 10]
        for name, f in statistics.items():
            for set_name, st in f["sets"].items():
                w = st["within_triplet"]
                L.append(f"| {name} | {set_name} | {w['N']} | {w['reads_2plus']} | {fmt(w['R0'])} | {fmt(w['R1'])} | "
                         f"{fmt(w['R2'])} | {fmt(w['E'])} | {fmt(w['D'])} | "
                         f"{fmt((w['null_refit'] or {}).get('ratio_to_null'))} | "
                         f"{fmt((w['null_fixed'] or {}).get('ratio_to_null'))} | {fmt(w['G'])} |")
        L += ["", "## Recurrent error haplotypes among reads with 3+ errors (section 6)", "",
              "The value is the excess recurrence relative to the specified pooled-site conditional null.", "",
              "| file | set | reads | observed | null mean | observed / null | null 2.5 % | null 97.5 % |",
              "|---|---|" + "---:|" * 6]
        for name, f in statistics.items():
            for set_name, st in f["sets"].items():
                r = st["recurrence"]
                L.append(f"| {name} | {set_name} | {r['reads']} | {r['observed']} | {fmt(r['null_mean'], 1)} | "
                         f"{fmt(r['ratio'])} | {fmt(r['p2_5'], 1)} | {fmt(r['p97_5'], 1)} |")
        L += ["", "## Ratios on collapsed sets (section 7, ratios only)", "",
              "| file | set | A: N | R0 | R1 | R2 | B: N | R0 | R1 | R2 |", "|---|---|" + "---:|" * 8]
        for name, f in statistics.items():
            for set_name, st in f["sets"].items():
                a, b = st["collapsed"]["A_3plus"], st["collapsed"]["B_1plus"]
                L.append(f"| {name} | {set_name} | " + " | ".join(
                    fmt(x) for x in (a["N"], a["R0"], a["R1"], a["R2"], b["N"], b["R0"], b["R1"], b["R2"])) + " |")
        L += ["", "Robustness values (section 9), the hexamer report of the (+) strand and the multiplicity "
                  "distributions are in `statistics.json` and `tables.tsv`."]
    return "\n".join(L) + "\n"


def build(zip_path, registration, sets_dir, out_dir, B=None, tables_only=False, jobs=1, command=()):
    zip_path, registration, sets_dir = Path(zip_path), Path(registration), Path(sets_dir)
    B = dict(REGISTERED_B, **(B or {}))
    if any(v < 0 for v in B.values()):
        raise R.Fatal("B cannot be negative")
    registered = all(B[k] >= REGISTERED_B[k] for k in REGISTERED_B)
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    manifest, sets, input_hashes = read_inputs(zip_path, registration, sets_dir)
    with new_folder(out_dir) as staging:
        digest = hashlib.sha256()
        work, tallies = [], {}                      # tables of every file first, statistics after
        with open(staging / "tables.tsv", "xb") as out, zipfile.ZipFile(zip_path) as zf, \
                open(sets_dir / "memberships.tsv", "rb") as table:
            def write(*fields):
                data = ("\t".join(str(x) for x in fields) + "\n").encode("ascii")
                out.write(data)
                digest.update(data)

            write(*TABLE_COLUMNS)
            if table.readline().decode("ascii").rstrip("\n").split("\t") != list(S.COLUMNS):
                raise R.Fatal("memberships.tsv has other columns than this version of step 2 writes")
            infos = [i for i in zf.infolist() if not i.is_dir()]
            members = S.processed_members(manifest)
            if list(sets["files"]) != list(members):
                raise R.Fatal("sets.json lists other files than the registration")
            for name, f in sets["files"].items():
                strand = f["strand"]
                spans, s2 = read_sets_of_file(zf, infos[f["member"]], f["member"], table, f)
                tallies[name] = s2
                for set_name, table_name, key, value in count_rows(f):
                    write(name, strand, set_name, table_name, key, value)
                for set_name in MATRIX_SETS:
                    codes = error_codes(bytes(spans[set_name]), strand)
                    for row in matrix_tables(codes, strand):
                        write(name, strand, set_name, *row)
                    matrix = staging / f"matrix_{f['member']}_{set_name}.npy"
                    np.save(matrix, codes, allow_pickle=False)
                    work.append((matrix, strand, set_name, B, name))
                for row in s2.rows():
                    write(name, strand, *row)
                print(f"{name}: tables written", file=sys.stderr)
            if table.readline():
                raise R.Fatal("memberships.tsv has more lines than the archive has records")

        statistics = {}
        if not tables_only:
            todo = [w[:4] for w in work]
            if jobs > 1:
                spawn = multiprocessing.get_context("spawn")        # the same start method on every system
                with ProcessPoolExecutor(max_workers=jobs, mp_context=spawn) as pool:
                    done = pool.map(_task, todo)
                    results = list(_progress(done, work))
            else:
                results = list(_progress(map(_task, todo), work))
            for (_, strand, set_name, _, name), result in zip(work, results):
                statistics.setdefault(name, dict(strand=strand, sets={}))["sets"][set_name] = result
        for matrix, *_ in work:
            matrix.unlink()

        outputs = {"tables.tsv": digest.hexdigest()}
        if not tables_only:
            body = dict(schema=SCHEMA, registered_B=registered, B=B, seeds=SEEDS,
                        archive_sha256=sets["archive_sha256"], files=statistics)
            data = (json.dumps(body, indent=1, sort_keys=True, allow_nan=False) + "\n").encode("ascii")
            write_durably(staging / "statistics.json", data)
            outputs["statistics.json"] = hashlib.sha256(data).hexdigest()
        text = report_text(sets, tallies, statistics, B, registered, tables_only).encode("utf-8")
        write_durably(staging / "report.md", text)
        outputs["report.md"] = hashlib.sha256(text).hexdigest()
        commit, tree, changes = R.git_state(ROOT, staging.resolve())
        report = dict(
            schema="track_b_run_report/1", step="03_report", archive_file=zip_path.name, **input_hashes,
            outputs=outputs, tables_only=tables_only, registered_B=registered, B=B, seeds=SEEDS, jobs=jobs,
            commit=commit, tree=tree, local_changes=changes,
            script_sha256={p: SA.hash_file(ROOT / p)[1] for p in SCRIPTS},
            prereg_sha256=SA.hash_file(ROOT / "analysis/results/PREREG.md")[1],
            alignment_spec_sha256=SA.hash_file(ROOT / "analysis/results/ALIGNMENT_SPEC.md")[1],
            python=platform.python_version(), numpy=np.__version__, isolated_mode=bool(sys.flags.isolated),
            system=platform.system(), machine=platform.machine(), command=list(command), started_utc=started,
            finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
        write_durably(staging / "run_report.json", R._dump(report))
    return outputs


def _progress(results, work):
    for (_, _, set_name, _, name), result in zip(work, results):
        print(f"{name} {set_name}: statistics done", file=sys.stderr)
        yield result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("archive", help="path of the registered fidelity_zenodo.zip")
    ap.add_argument("--registration", required=True, help="folder written by track_b_00_register.py")
    ap.add_argument("--sets", required=True, help="folder written by track_b_02_sets.py")
    ap.add_argument("--out", required=True, help="new folder for the output files (must not exist)")
    ap.add_argument("--tables-only", action="store_true", help="stop after the descriptive tables")
    ap.add_argument("--null-B", type=int, default=REGISTERED_B["null"])
    ap.add_argument("--recurrence-B", type=int, default=REGISTERED_B["recurrence_primary"])
    ap.add_argument("--recurrence-B-other", type=int, default=REGISTERED_B["recurrence_other"])
    ap.add_argument("--jobs", type=int, default=1, help="processes for the statistics; the numbers do not depend on it")
    a = ap.parse_args(argv)
    B = dict(null=a.null_B, recurrence_primary=a.recurrence_B, recurrence_other=a.recurrence_B_other)
    command = ["python3"] + (["-I"] if sys.flags.isolated else []) + [
        "analysis/track_b_03_report.py", Path(a.archive).name, "--registration", Path(a.registration).name,
        "--sets", Path(a.sets).name, "--out", Path(a.out).name, "--null-B", str(a.null_B), "--recurrence-B",
        str(a.recurrence_B), "--recurrence-B-other", str(a.recurrence_B_other), "--jobs", str(a.jobs)
    ] + (["--tables-only"] if a.tables_only else [])
    try:
        build(*(Path(p).expanduser() for p in (a.archive, a.registration, a.sets, a.out)), B=B,
              tables_only=a.tables_only, jobs=a.jobs, command=command)
    except (R.Fatal, OSError, ValueError, KeyError, zipfile.BadZipFile) as e:
        print(f"no report written: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
