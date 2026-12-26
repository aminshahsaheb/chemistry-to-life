"""The adversarial generators of OPEN-7 (GPT, round 30): compensating deletions and insertions against the rules that
decide which reads enter the positional matrix. Text of record: analysis/results/SCENARIOS_OPEN7.md. Synthetic only.

    python3 -I analysis/open7_scenarios.py run --out DIR [--jobs 2]    # 12 arms x 2 strands x 10 repetitions
    python3 -I analysis/open7_scenarios.py summary DIR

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
from analysis import selection_bias as X  # noqa: E402
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis import track_b_00_register as R  # noqa: E402
from analysis import track_b_03_report as T  # noqa: E402
from analysis.track_a_authors_filter import CORRECT, LENGTH  # noqa: E402


class Arm(NamedTuple):
    name: str
    kind: str                # "H" or "L3"
    pair: float              # probability of a deletion-insertion pair
    rate: float              # substitution rate (0: none)


ARMS = tuple([Arm(f"{k}-p{int(p * 100):02d}", k, p, 0.0) for k in ("H", "L3") for p in (0.05, 0.20)]
             + [Arm(f"M-s{int(s * 1000):03d}-{k}-p{int(p * 100):02d}", k, p, s)
                for s in (0.005, 0.02) for k in ("H", "L3") for p in (0.05, 0.20)])
ARM = {a.name: a for a in ARMS}
STRANDS = ("minus", "plus")
REPETITIONS = range(1, 11)
N_READS = 50_000
LO, HI = R.WINDOW
WIDTH = HI - LO
BASES = "ACGT"
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
TRANSVERSIONS = {"A": "CT", "G": "CT", "C": "AG", "T": "AG"}
SPOT_CHECKS = 200
SCRIPTS = ("analysis/open7_scenarios.py", "analysis/selection_bias.py") + T.SCRIPTS


def seed_of(arm: str, strand: str, repetition: int) -> int:
    text = f"OPEN7|{arm}|{strand}|{repetition}"
    return int.from_bytes(hashlib.sha256(text.encode("ascii")).digest()[:8], "big")


def homopolymer_runs(window: str):
    """(start, length) of every maximal run of two or more equal letters."""
    runs, start = [], 0
    for i in range(1, len(window) + 1):
        if i == len(window) or window[i] != window[start]:
            if i - start >= 2:
                runs.append((start, i - start))
            start = i
    return runs


def move_block(window: str, start: int, length: int, block: str, rng):
    """Delete window[start:start+length] and insert `block` into another gap of what is left, never giving the window
    back unchanged."""
    rest = window[:start] + window[start + length:]
    gaps = [g for g in range(len(rest) + 1) if g != start and rest[:g] + block + rest[g:] != window]
    gap = gaps[rng.integers(len(gaps))]
    return rest[:gap] + block + rest[gap:]


def generate(arm: str, strand: str, repetition: int, n: int = N_READS):
    """(list of n spans of 74 letters in reference orientation, boolean array: the read carries a pair)."""
    a = ARM[arm]
    reference = CORRECT[strand]
    rng = np.random.default_rng(seed_of(arm, strand, repetition))
    window = reference[LO:HI]
    windows = [window] * n
    if a.rate:
        where = rng.random((n, WIDTH)) < a.rate
        reads, places = np.nonzero(where)
        kinds = rng.random(len(reads))
        edited = {}
        for read, place, u in zip(reads.tolist(), places.tolist(), kinds.tolist()):
            letters = edited.setdefault(read, list(window))
            old = window[place]
            letters[place] = TRANSITION[old] if u < 0.7 else TRANSVERSIONS[old][int(u >= 0.85)]
        for read, letters in edited.items():
            windows[read] = "".join(letters)
    paired = rng.random(n) < a.pair
    runs = homopolymer_runs(window)
    for read in np.flatnonzero(paired).tolist():
        current = windows[read]
        if a.kind == "H":
            length = int(rng.integers(1, 3))
            eligible = [r for r in runs if r[1] >= length]
            run_start, run_length = eligible[rng.integers(len(eligible))]
            start = run_start + int(rng.integers(run_length - length + 1))
            block = current[start:start + length]
        else:
            length = 3
            start = int(rng.integers(WIDTH - length + 1))
            if rng.random() < 0.5:
                block = current[start:start + length]
            else:
                block = "".join(BASES[i] for i in rng.integers(0, 4, size=length))
        windows[read] = move_block(current, start, length, block, rng)
    head, tail = reference[:LO], reference[HI:]
    return [head + w + tail for w in windows], paired


def alignment_costs(spans: np.ndarray, reference: np.ndarray):
    """Unit-cost global alignment of many reads of one length against one reference at once. Returns the optimal cost
    and whether there is more than one optimal alignment. Second implementation, checked against the pipeline's."""
    n, length = spans.shape
    columns = spans.T                                            # columns[j - 1]: letter j of every read
    cost = np.repeat(np.arange(length + 1, dtype=np.int16)[:, None], n, axis=1)
    ways = np.ones((length + 1, n), dtype=np.uint8)              # 1, or 2 for "more than one"
    for i in range(1, len(reference) + 1):
        new_cost = np.empty_like(cost)
        new_ways = np.empty_like(ways)
        new_cost[0], new_ways[0] = i, 1
        for j in range(1, length + 1):
            diagonal = cost[j - 1] + (columns[j - 1] != reference[i - 1])
            up = cost[j] + 1
            left = new_cost[j - 1] + 1
            best = np.minimum(np.minimum(diagonal, up), left)
            total = (diagonal == best) * ways[j - 1] + (up == best) * ways[j] + (left == best) * new_ways[j - 1]
            new_cost[j], new_ways[j] = best, np.minimum(total, 2)
        cost, ways = new_cost, new_ways
    return cost[length], ways[length] > 1


def apply_rules(spans, strand):
    """Per rule of selection_bias.RULES a boolean array over the reads, the gap_tied array and the matrix codes."""
    reference = np.frombuffer(CORRECT[strand].encode(), dtype=np.uint8)
    joined = "".join(spans).encode()
    letters = np.frombuffer(joined, dtype=np.uint8).reshape(len(spans), LENGTH)
    mismatches = (letters != reference).sum(axis=1)
    cost, several = mismatches.astype(np.int16), np.zeros(len(spans), dtype=bool)
    hard = np.flatnonzero(mismatches >= 2)          # with fewer, the only optimum is the position-by-position one
    if len(hard):
        cost[hard], several[hard] = alignment_costs(letters[hard], reference)
    saving = mismatches - cost
    flags = {"registered": (saving == 0) & ~several, "saving 0": saving == 0, "saving <= 1": saving <= 1,
             "all": np.ones(len(spans), dtype=bool)}
    return flags, (saving == 0) & several, hard, T.error_codes(joined, strand)


def spot_check(spans, strand, flags, hard, checks, rng):
    """The same reads through the aligner of the pipeline; raises on any disagreement."""
    chosen = hard if len(hard) <= checks else np.sort(rng.choice(hard, size=checks, replace=False))
    for i in chosen.tolist():
        own = tuple(bool(flags[rule][i]) for rule in X.RULES)
        piped = tuple(bool(v) for v in X.kept(CORRECT[strand], spans[i]))
        if own != piped:
            raise AssertionError(f"read {i}: the two aligners disagree, {own} against {piped}, on {spans[i]}")
    return len(chosen)


def numbers(codes, strand):
    w = T.within_triplet(codes, strand, B=0, seed=0)
    return {k: w[k] for k in ("N", "reads_2plus", "R0", "R1", "R2", "E")}


def run_one(arm, strand, repetition, n=N_READS, checks=SPOT_CHECKS):
    spans, paired = generate(arm, strand, repetition, n)
    flags, tied, hard, codes = apply_rules(spans, strand)
    checked = spot_check(spans, strand, flags, hard, checks, np.random.default_rng(1))
    rules = {}
    for rule in X.RULES:
        keep = flags[rule]
        rules[rule] = dict(numbers(codes[keep], strand), with_pair=int((keep & paired).sum()),
                           share_of_pair_reads=(float((keep & paired).sum() / paired.sum()) if paired.any() else None))
    return dict(arm=arm, strand=strand, repetition=repetition, seed=seed_of(arm, strand, repetition), reads=n,
                with_pair=int(paired.sum()), gap_tied=int(tied.sum()), gap_tied_with_pair=int((tied & paired).sum()),
                reads_checked_against_the_pipeline_aligner=checked, rules=rules,
                truth=numbers(codes[~paired], strand))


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


def median(values, digits=3):
    v = [x for x in values if x is not None]
    return f"{np.median(v):.{digits}f}" if v else "n/e"


def summary(out_dir):
    """Markdown tables: medians over the repetitions, per arm and strand."""
    results = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(Path(out_dir).glob("*.json"))
               if not p.name.startswith("run_report")]
    good = [r for r in results if "failed" not in r]
    lines = [f"data sets: {len(results)}, failed: {len(results) - len(good)}", ""]
    short = {"registered": "registered", "saving 0": "saving 0", "saving <= 1": "saving <= 1", "all": "all"}
    for title, key, digits in (("Share of the reads that carry a pair and enter the matrix", "share_of_pair_reads", 3),
                               ("R0", "R0", 3), ("E", "E", 2)):
        extra = ["truth"] if key != "share_of_pair_reads" else []
        head = [short[r] for r in X.RULES] + extra
        lines += [f"### {title}", "", "| arm | strand | " + " | ".join(head) + " | runs with a value |",
                  "|---|---|" + "---:|" * (len(head) + 1)]
        for a in ARMS:
            for s in STRANDS:
                rows = [r for r in good if r["arm"] == a.name and r["strand"] == s]
                if not rows:
                    continue
                cells = [median([r["rules"][rule][key] for r in rows], digits) for rule in X.RULES]
                cells += [median([r["truth"][key] for r in rows], digits) for _ in extra]
                have = "/".join(str(sum(r["rules"][rule][key] is not None for r in rows)) for rule in X.RULES)
                lines.append(f"| {a.name} | {s} | " + " | ".join(cells) + f" | {have} |")
        lines.append("")
    lines += ["### Reads and ties (medians)", "",
              "| arm | strand | reads with a pair | gap_tied | of them with a pair | N registered | N saving 0 "
              "| N saving <= 1 |", "|---|---|" + "---:|" * 6]
    for a in ARMS:
        for s in STRANDS:
            rows = [r for r in good if r["arm"] == a.name and r["strand"] == s]
            if rows:
                lines.append(f"| {a.name} | {s} | " + " | ".join(
                    [median([r[k] for r in rows], 0) for k in ("with_pair", "gap_tied", "gap_tied_with_pair")]
                    + [median([r["rules"][rule]["N"] for r in rows], 0) for rule in X.RULES[:3]]) + " |")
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
