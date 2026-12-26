"""OPEN7-B3 (GPT, round 31): a compensating deletion and insertion of three letters at triplet-block boundaries,
against the rules that decide which reads enter the positional matrix. Text of record:
analysis/results/SCENARIOS_OPEN7B3.md, committed before the first run. Synthetic only.

    python3 -I analysis/open7b3_scenarios.py run --out DIR [--jobs 2]    # 12 arms x 2 strands x 10 repetitions
    python3 -I analysis/open7b3_scenarios.py summary DIR

`run` writes one JSON file per data set and leaves existing files alone; a data set that fails leaves a file that says
so. No label and no threshold is built on any of this.
"""
import argparse
import hashlib
import json
import multiprocessing
import platform
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import NamedTuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analysis import open7_scenarios as O  # noqa: E402
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis import track_b_00_register as R  # noqa: E402
from analysis import track_b_02_sets as S  # noqa: E402
from analysis import track_b_03_report as T  # noqa: E402
from analysis.track_a_authors_filter import CORRECT, LEFT, LENGTH, RIGHT, authors_filter, rc_dna  # noqa: E402


class Arm(NamedTuple):
    name: str
    rate: float              # substitution rate p (0: none)
    kind: str                # what is inserted: "copy" of the deleted letters, or "random" letters
    pair: float              # probability q of the deletion-insertion pair


ARMS = tuple(Arm(f"s{int(round(p * 1000)):03d}-{k}-q{int(round(q * 100)):02d}", p, k, q)
             for p in (0.0, 0.005, 0.02) for k in ("copy", "random") for q in (0.05, 0.20))
ARM = {a.name: a for a in ARMS}
STRANDS = O.STRANDS
REPETITIONS = range(1, 11)
N_READS = 50_000
LO, HI = R.WINDOW
BASES = "ACGT"
MIN_APART = 2                # donor and receiver differ by at least this much in the list of triplet blocks
SETS = ("S0-direct", "S0-model", "S0-anchor", "S0-save1", "S1", "S1-anchor")   # S0-direct: added, no alignment rule
MEMBERSHIP = dict(zip(SETS, ("s0_direct", "s0_model", "s0_anchor", "s0_save1", "s1", "s1_anchor")))
STATISTICS = ("N", "reads_2plus", "R0", "R1", "R2", "E", "D")
SPOT_CHECKS = 200
SCRIPTS = tuple(dict.fromkeys(("analysis/open7b3_scenarios.py", "analysis/track_b_02_sets.py") + O.SCRIPTS))


def seed_of(arm: str, strand: str, repetition: int) -> int:
    text = f"OPEN7-B3|{arm}|{strand}|{repetition:02d}"
    return int.from_bytes(hashlib.sha256(text.encode("ascii")).digest()[:8], "big")


def block_starts(strand: str):
    """0-based window positions at which the triplet blocks of the statistic start; the (+) hexamer is in none."""
    return [first - LO for first, _last in R.TRIPLETS[strand]]


def block_pairs(strand: str):
    """Every ordered (donor, receiver) pair of block indices that are neither the same nor adjacent in the list."""
    n = len(block_starts(strand))
    return [(i, j) for i in range(n) for j in range(n) if abs(i - j) >= MIN_APART]


def move_triplet(window: str, donor: int, receiver: int, letters: str) -> str:
    """Delete window[donor:donor+3] and insert `letters` in front of the letter that stood at `receiver`. Both are
    start positions of triplet blocks of the unchanged window."""
    rest = window[:donor] + window[donor + 3:]
    at = receiver - 3 if donor < receiver else receiver
    return rest[:at] + letters + rest[at:]


def generate(arm: str, strand: str, repetition: int, n: int = N_READS):
    """(n spans of 74 letters in reference orientation, paired: bool array, apart: distance of the two blocks in the
    block list (0 without a pair), unchanged: the pair gave back the letters the read already had)."""
    a = ARM[arm]
    reference = CORRECT[strand]
    rng = np.random.default_rng(seed_of(arm, strand, repetition))
    window = reference[LO:HI]
    windows = [window] * n
    if a.rate:
        reads, places = np.nonzero(rng.random((n, HI - LO)) < a.rate)
        kinds = rng.random(len(reads))
        edited = {}
        for read, place, u in zip(reads.tolist(), places.tolist(), kinds.tolist()):
            letters = edited.setdefault(read, list(window))
            old = window[place]
            letters[place] = O.TRANSITION[old] if u < 0.7 else O.TRANSVERSIONS[old][int(u >= 0.85)]
        for read, letters in edited.items():
            windows[read] = "".join(letters)
    paired = rng.random(n) < a.pair
    apart, unchanged = np.zeros(n, dtype=np.int16), np.zeros(n, dtype=bool)
    starts, pairs = block_starts(strand), block_pairs(strand)
    for read in np.flatnonzero(paired).tolist():
        current = windows[read]
        i, j = pairs[rng.integers(len(pairs))]
        if a.kind == "copy":
            letters = current[starts[i]:starts[i] + 3]
        else:
            letters = "".join(BASES[b] for b in rng.integers(0, 4, size=3))
        windows[read] = move_triplet(current, starts[i], starts[j], letters)
        apart[read], unchanged[read] = abs(i - j), windows[read] == current
    head, tail = reference[:LO], reference[HI:]
    return [head + w + tail for w in windows], paired, apart, unchanged


def primer_conditions(spans):
    """What the sets ask of the primer sites, read from each record with the functions of step 2: the two boolean
    arrays say whether a read reaches the alignment rule of S0 and of S1. A record whose span between the sites is not
    the span that was built stops the data set."""
    s0, s1 = np.zeros(len(spans), dtype=bool), np.zeros(len(spans), dtype=bool)
    for i, span in enumerate(spans):
        record = rc_dna(span)
        if authors_filter(record) != span:
            raise AssertionError(f"read {i}: the authors' filter does not give the span back")
        s0[i] = len(S.occurrences(record, LEFT)) == 1 and len(S.occurrences(record, RIGHT)) == 1
        cl, cr = S.candidates(record, LEFT), S.candidates(record, RIGHT)
        s1[i] = (len(cl) == 1 and len(cr) == 1 and cl[0] + len(LEFT) <= cr[0]
                 and cr[0] + len(RIGHT) - cl[0] == LENGTH)
    return s0, s1


def memberships(spans, strand):
    """(dict set -> boolean array, tied: saving 0 with more than one optimum, saving1: a gap saves exactly one unit,
    hard: the reads that went through the dynamic programme, matrix codes)."""
    flags, tied, hard, codes = O.apply_rules(spans, strand)
    s0, s1 = primer_conditions(spans)
    member = {"S0-direct": np.ones(len(spans), dtype=bool),
              "S0-model": s0 & flags["registered"], "S0-anchor": s0 & flags["saving 0"],
              "S0-save1": s0 & flags["saving <= 1"],
              "S1": s1 & flags["registered"], "S1-anchor": s1 & flags["saving 0"]}
    return member, tied, flags["saving <= 1"] & ~flags["saving 0"], hard, codes


def spot_check(spans, strand, member, hard, checks, rng):
    """The same records through classify() of step 2; raises on any disagreement. `checks` reads that needed the
    dynamic programme and a quarter as many that did not."""
    easy = np.setdiff1d(np.arange(len(spans)), hard)
    chosen = []
    for pool, size in ((hard, checks), (easy, checks // 4)):
        chosen += (pool if len(pool) <= size else np.sort(rng.choice(pool, size=size, replace=False))).tolist()
    for i in chosen:
        m = S.classify(rc_dna(spans[i]), strand)
        for name, field in MEMBERSHIP.items():
            if (getattr(m, field) == "in") != bool(member[name][i]):
                raise AssertionError(f"read {i}: {name} is {getattr(m, field)!r} in step 2, on {spans[i]}")
    return len(chosen)


def numbers(codes, strand):
    w = T.within_triplet(codes, strand, B=0, seed=0)
    return {k: w[k] for k in STATISTICS}


def run_one(arm, strand, repetition, n=N_READS, checks=SPOT_CHECKS):
    spans, paired, apart, unchanged = generate(arm, strand, repetition, n)
    member, tied, saving1, hard, codes = memberships(spans, strand)
    checked = spot_check(spans, strand, member, hard, checks, np.random.default_rng(1))
    sets = {}
    for name in SETS:
        keep = member[name]
        sets[name] = dict(
            numbers(codes[keep], strand), with_pair=int((keep & paired).sum()),
            share_of_pair_reads=float((keep & paired).sum() / paired.sum()) if paired.any() else None,
            tied_members=int((keep & tied).sum()), saving1_members=int((keep & saving1).sum()),
            members_without_pair=numbers(codes[keep & ~paired], strand),
            pair_members_by_distance={"2": int((keep & (apart == 2)).sum()), "3+": int((keep & (apart >= 3)).sum())})
    return dict(arm=arm, strand=strand, repetition=repetition, seed=seed_of(arm, strand, repetition), reads=n,
                with_pair=int(paired.sum()), pairs_that_changed_nothing=int(unchanged.sum()),
                pair_reads_by_distance={"2": int((apart == 2).sum()), "3+": int((apart >= 3).sum())},
                reads_checked_against_step_2=checked, sets=sets, reads_without_pair=numbers(codes[~paired], strand))


def file_name(arm, strand, repetition):
    return f"{arm}_{strand}_{repetition:02d}.json"


def _job(args):
    out, arm, strand, repetition, n = args
    path = Path(out) / file_name(arm, strand, repetition)
    try:
        result = run_one(arm, strand, repetition, n=n)
    except Exception:                                  # a failed data set stays in the record
        result = dict(arm=arm, strand=strand, repetition=repetition, failed=traceback.format_exc())
    temporary = path.with_suffix(".partial")
    temporary.write_text(json.dumps(result, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    temporary.replace(path)
    return path.name, "failed" not in result


def run(out_dir, jobs=1, n=N_READS, arms=None, repetitions=REPETITIONS, command=()):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    todo = [(str(out_dir), a, s, r, n) for a in (arms or [x.name for x in ARMS]) for s in STRANDS for r in repetitions
            if not (out_dir / file_name(a, s, r)).exists()]
    commit, tree, changes = R.git_state(ROOT, out_dir.resolve())
    report = dict(commit=commit, tree=tree, local_changes=changes, python=platform.python_version(),
                  numpy=np.__version__, rng="numpy.random.default_rng (PCG64)", platform=platform.platform(),
                  command=list(command), jobs=jobs, isolated_mode=bool(sys.flags.isolated), reads_per_set=n,
                  data_sets_in_this_call=len(todo), script_sha256={s: SA.hash_file(ROOT / s)[1] for s in SCRIPTS})
    number = 1 + len(list(out_dir.glob("run_report_*.json")))
    (out_dir / f"run_report_{number}.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n",
                                                       encoding="utf-8")
    pool = (ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("spawn"))
            if jobs > 1 else None)
    try:
        for name, good in (pool.map(_job, todo) if pool else map(_job, todo)):
            print(name, "done" if good else "FAILED", flush=True)
    finally:
        if pool:
            pool.shutdown()


def spread(values, digits=2):
    """median (smallest to largest) of the repetitions that have a value; "n/e" when none has."""
    v = [x for x in values if x is not None]
    if not v:
        return "n/e"
    short = "" if len(v) == len(values) else f" [{len(v)}]"
    return f"{np.median(v):.{digits}f} ({min(v):.{digits}f} to {max(v):.{digits}f}){short}"


def load(out_dir):
    return [json.loads(p.read_text(encoding="utf-8")) for p in sorted(Path(out_dir).glob("*.json"))
            if not p.name.startswith("run_report")]


def summary(out_dir):
    """Markdown tables: median and range over the repetitions, per arm and strand."""
    results = load(out_dir)
    good = [r for r in results if "failed" not in r]
    lines = [f"data sets: {len(results)}, failed: {len(results) - len(good)}", "",
             "Median over the repetitions, with the smallest and largest value. `n/e`: not estimable in every "
             "repetition; `[k]`: only k repetitions have a value.", ""]

    def table(title, columns, cell):
        out = [f"### {title}", "", "| arm | strand | " + " | ".join(columns) + " |",
               "|---|---|" + "---:|" * len(columns)]
        for a in ARMS:
            for s in STRANDS:
                rows = [r for r in good if r["arm"] == a.name and r["strand"] == s]
                if rows:
                    out.append(f"| {a.name} | {s} | " + " | ".join(cell(rows, c) for c in columns) + " |")
        return out + [""]

    ruled = SETS[1:]
    lines += table("Share of the reads with a pair that enter a set", ruled,
                   lambda rows, c: spread([r["sets"][c]["share_of_pair_reads"] for r in rows], 3))
    for statistic in ("R0", "R1", "R2", "E", "D"):
        lines += table(statistic, SETS + ("reads without a pair",),
                       lambda rows, c, k=statistic: spread(
                           [(r["reads_without_pair"] if c == "reads without a pair" else r["sets"][c])[k]
                            for r in rows], 3 if k == "D" else 2))
    for statistic in ("R0", "E"):
        lines += table(f"{statistic} of the members of a set that carry no pair", ruled,
                       lambda rows, c, k=statistic: spread([r["sets"][c]["members_without_pair"][k] for r in rows]))
    lines += table("Reads in the set (N)", SETS, lambda rows, c: spread([r["sets"][c]["N"] for r in rows], 0))
    lines += table("Members with tied gapped optima (saving 0)", ruled,
                   lambda rows, c: spread([r["sets"][c]["tied_members"] for r in rows], 0))
    lines += table("Members in which a gap saves exactly one unit", ("S0-save1",),
                   lambda rows, c: spread([r["sets"][c]["saving1_members"] for r in rows], 0))
    lines += table("Share of the pair reads that enter, by distance of the two blocks (2, or 3 and more)",
                   tuple(f"{c} at {d}" for c in ("S0-model", "S0-anchor") for d in ("2", "3+")),
                   lambda rows, c: spread([r["sets"][c.split(" at ")[0]]["pair_members_by_distance"][c.split(" at ")[1]]
                                           / r["pair_reads_by_distance"][c.split(" at ")[1]] for r in rows], 3))
    lines += table("Pairs that left the read unchanged (count)", ("count",),
                   lambda rows, c: spread([r["pairs_that_changed_nothing"] for r in rows], 0))
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    r = sub.add_parser("run")
    r.add_argument("--out", required=True)
    r.add_argument("--jobs", type=int, default=1)
    s = sub.add_parser("summary")
    s.add_argument("dir")
    args = ap.parse_args(argv)
    if args.what == "run":
        run(args.out, jobs=args.jobs, command=["python3", "-I", *sys.argv] if sys.flags.isolated else sys.argv)
    else:
        print(summary(args.dir), end="")


if __name__ == "__main__":
    main()
