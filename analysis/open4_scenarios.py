"""The three independent error scenarios of PREREG precondition 1 (OPEN-4), generators A, B and C of GPT (round 28,
with his six clarifications of round 29). Text of record: analysis/results/SCENARIOS_OPEN4.md. Synthetic reads only.

    python3 -I analysis/open4_scenarios.py run --out DIR [--jobs 2]       # 3 generators x 2 strands x 10 repetitions
    python3 -I analysis/open4_scenarios.py summary DIR                    # one table from the files of a run
    python3 -I analysis/open4_scenarios.py archive GENERATOR REP OUT.zip  # an archive of the real layout for steps 0-3

`run` writes one JSON file per data set and leaves existing files alone, so an interrupted run can be continued with
the same command; a data set that fails leaves a file that says so. Step 2 decides which records reach S0-direct,
the four rules of analysis/selection_bias.py divide them (one of them is the registered S0-model) and the numbers come
from the functions of step 3. No label and no threshold is built on any of this.
"""
import argparse
import hashlib
import json
import multiprocessing
import platform
import sys
import traceback
import zipfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analysis import selection_bias as X  # noqa: E402
from analysis import stage_a_inventory as SA  # noqa: E402
from analysis import track_b_00_register as R  # noqa: E402
from analysis import track_b_02_sets as S  # noqa: E402
from analysis import track_b_03_report as T  # noqa: E402
from analysis.track_a_authors_filter import CORRECT, LENGTH, authors_filter, rc_dna  # noqa: E402

GENERATORS = ("A", "B", "C")
STRANDS = ("minus", "plus")
REPETITIONS = range(1, 11)
N_READS = 50_000
RECURRENCE_FOR = ("registered", "saving 0")        # sections 6 and 7: the registered set and the proposed one
LO, HI = R.WINDOW
BASES = "ACGT"
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
TRANSVERSIONS = {"A": "CT", "G": "CT", "C": "AG", "T": "AG"}
SCRIPTS = ("analysis/open4_scenarios.py", "analysis/selection_bias.py") + T.SCRIPTS


def seed_of(generator: str, strand: str, repetition: int) -> int:
    text = f"OPEN4|{generator}|{strand}|{repetition}"
    return int.from_bytes(hashlib.sha256(text.encode("ascii")).digest()[:8], "big")


def rates_of_a(phi: float, p0: float = 0.005):
    """A: the 45 position rates, a sinusoid of period 17 and amplitude 0.30, rescaled to the mean p0."""
    rate = p0 * (1 + 0.30 * np.sin(2 * np.pi * (np.arange(HI - LO) + phi) / 17))
    return rate * p0 / rate.mean()


def error_positions(generator, rng, n):
    """Boolean n x 45: which window positions are substituted."""
    width = HI - LO
    if generator == "A":
        phi = rng.uniform(0, 17)
        return rng.random((n, width)) < rates_of_a(phi)
    if generator == "B":
        rate = rng.beta(1.75, 173.25, size=(n, 1))
        return rng.random((n, width)) < rate
    if generator == "C":
        rate = np.full((n, width), 0.002)
        hit = np.flatnonzero(rng.random(n) < 0.05)
        lengths = rng.choice((1, 2, 3), size=len(hit), p=(0.5, 0.3, 0.2))
        starts = rng.integers(0, width - lengths + 1)          # the whole segment fits in the window
        for read, start, length in zip(hit, starts, lengths):
            rate[read, start:start + length] = 0.30             # replaces the background
        return rng.random((n, width)) < rate
    raise ValueError(f"unknown generator {generator!r}")


def generate(generator: str, strand: str, repetition: int, n: int = N_READS):
    """n records in the orientation of the FASTA files: the reference with errors in the 45 window positions only,
    reverse-complemented."""
    rng = np.random.default_rng(seed_of(generator, strand, repetition))
    reference = CORRECT[strand]
    where = error_positions(generator, rng, n)
    reads, columns = np.nonzero(where)
    u = rng.random(len(reads))                                  # transition 0.7, each transversion 0.15
    windows = {}
    for read, j, x in zip(reads.tolist(), columns.tolist(), u.tolist()):
        window = windows.get(read)
        if window is None:
            window = windows[read] = list(reference[LO:HI])
        base = reference[LO + j]
        window[j] = TRANSITION[base] if x < 0.7 else TRANSVERSIONS[base][int(x >= 0.85)]
    if generator == "A":                                        # indels after the substitutions, one by one
        count = rng.poisson(0.01, size=n)
        for read in np.flatnonzero(count).tolist():
            window = windows.get(read) or list(reference[LO:HI])
            for _ in range(count[read]):
                if rng.random() < 0.5:
                    place = int(rng.integers(0, len(window) + 1))
                    window.insert(place, BASES[int(rng.integers(0, 4))])
                elif window:
                    del window[int(rng.integers(0, len(window)))]
            windows[read] = window
    plain = rc_dna(reference)
    head, tail = reference[:LO], reference[HI:]
    return [plain if read not in windows else rc_dna(head + "".join(windows[read]) + tail) for read in range(n)]


def run_one(generator, strand, repetition, n=N_READS, B=None):
    """One data set. Step 2 decides which records reach S0-direct; the four rules of analysis/selection_bias.py
    divide those reads ("registered" equals S0-model when no primer is repeated, which is checked); sections 5 to 7
    are computed with the functions of step 3."""
    B = dict(T.REGISTERED_B, **(B or {}))
    records = generate(generator, strand, repetition, n)
    status, spans = Counter(), {rule: bytearray() for rule in X.RULES}
    model, reference = 0, CORRECT[strand]
    for record in records:
        m = S.classify(record, strand)
        status[str(m.status)] += 1
        model += m.s0_model == "in"
        if m.s0_direct == "in":
            span = authors_filter(record)
            for rule, keep in zip(X.RULES, X.kept(reference, span)):
                if keep:
                    spans[rule] += span.encode("ascii")
    if model != len(spans["registered"]) // LENGTH:
        raise ValueError("the registered rule and step 2 disagree on S0-model")
    sets = {}
    for rule in X.RULES:
        codes = T.error_codes(bytes(spans[rule]), strand)
        sets[rule] = dict(N=len(codes), within_triplet=T.within_triplet(codes, strand, B["null"], T.SEEDS["null"]))
        if rule in RECURRENCE_FOR:
            sets[rule]["recurrence"] = T.recurrence(codes, strand, B["recurrence_primary"], T.SEEDS["recurrence"])
            sets[rule]["collapsed"] = {"A_3plus": T.frame_ratios(T.collapsed(codes, 3), strand),
                                       "B_1plus": T.frame_ratios(T.collapsed(codes, 1), strand)}
    return dict(
        generator=generator, strand=strand, repetition=repetition, seed=seed_of(generator, strand, repetition),
        n=n, records_sha256=hashlib.sha256("\n".join(records).encode("ascii")).hexdigest(),
        status=dict(sorted(status.items())), B=B, sets=sets)


def _job(job):
    generator, strand, repetition, n, B, path = job
    try:
        result = run_one(generator, strand, repetition, n, B)
    except Exception:                      # a failed run is kept and named, never silently repeated
        result = dict(generator=generator, strand=strand, repetition=repetition, failed=traceback.format_exc())
    data = (json.dumps(result, indent=1, sort_keys=True, allow_nan=False) + "\n").encode("ascii")
    with open(path, "xb") as fh:
        fh.write(data)
    return path.name


def run(out_dir, n=N_READS, B=None, jobs=1, generators=GENERATORS, repetitions=REPETITIONS):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    todo = [(g, s, r, n, B, out_dir / f"{g}_{s}_{r:02d}.json") for g in generators for r in repetitions
            for s in STRANDS]
    todo = [t for t in todo if not t[-1].exists()]
    commit, tree, changes = R.git_state(ROOT, out_dir.resolve())
    report = dict(commit=commit, tree=tree, local_changes=changes, python=platform.python_version(),
                  rng="numpy.random.default_rng (PCG64)",
                  numpy=np.__version__, isolated_mode=bool(sys.flags.isolated), data_sets_in_this_call=len(todo),
                  script_sha256={p: SA.hash_file(ROOT / p)[1] for p in SCRIPTS})
    number = len(list(out_dir.glob("run_report_*.json"))) + 1
    with open(out_dir / f"run_report_{number}.json", "xb") as fh:
        fh.write(R._dump(report))
    if jobs > 1:
        with ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("spawn")) as pool:
            for name in pool.map(_job, todo):
                print(name, flush=True)
    else:
        for job in todo:
            print(_job(job), flush=True)


def summary(run_dir):
    """Markdown tables of a run: median (minimum to maximum) over the repetitions. No threshold."""
    results = [json.loads(p.read_text()) for p in sorted(Path(run_dir).glob("[ABC]_*.json"))]
    failed = [r for r in results if "failed" in r]
    def spread(values, digits=3):
        values = [v for v in values if v is not None]
        if not values:
            return "NOT ESTIMABLE"
        return f"{np.median(values):.{digits}f} ({min(values):.{digits}f} to {max(values):.{digits}f})"

    lines = [f"data sets: {len(results)}, failed: {len(failed)}", "",
             "Median over the repetitions (minimum to maximum). The rules are those of analysis/selection_bias.py; "
             "`registered` is S0-model and `all` is S0-direct.", "", "### Within-triplet statistic (section 5)", "",
             "| generator | strand | rule | runs | N | reads with 2+ errors | R0 | R1 | R2 | D / refit null | "
             "runs with D above the null's 97.5th percentile |", "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    recurrent = ["", "### Recurrent haplotypes among reads with 3+ errors (section 6) and collapsed ratios (section 7)",
                 "", "| generator | strand | rule | reads with 3+ errors | observed / null mean | runs above the null's "
                 "97.5th percentile | R0, every haplotype with 3+ errors once | R0, every haplotype once |",
                 "|---|---|---|---:|---:|---:|---:|---:|"]
    for g in GENERATORS:
        for s in STRANDS:
            rows = [r for r in results if "failed" not in r and r["generator"] == g and r["strand"] == s]
            if not rows:
                continue
            for rule in X.RULES:
                sets = [r["sets"][rule] for r in rows]
                w = [x["within_triplet"] for x in sets]
                with_null = [x for x in w if x["null_refit"] and x["D"] is not None]
                above = sum(x["D"] > x["null_refit"]["null_p975"] for x in with_null)
                lines.append(
                    f"| {g} | {s} | {rule} | {len(rows)} | {spread([x['N'] for x in sets], 0)} | "
                    f"{spread([x['reads_2plus'] for x in w], 0)} | {spread([x['R0'] for x in w])} | "
                    f"{spread([x['R1'] for x in w])} | {spread([x['R2'] for x in w])} | "
                    f"{spread([x['null_refit']['ratio_to_null'] for x in with_null])} | {above} of {len(with_null)} |")
                if rule in RECURRENCE_FOR:
                    rec = [x["recurrence"] for x in sets]
                    tested = [x for x in rec if x["p97_5"] is not None]
                    recurrent.append(
                        f"| {g} | {s} | {rule} | {spread([x['reads'] for x in rec], 0)} | "
                        f"{spread([x['ratio'] for x in rec])} | {sum(x['observed'] > x['p97_5'] for x in tested)} of "
                        f"{len(tested)} | {spread([x['collapsed']['A_3plus']['R0'] for x in sets])} | "
                        f"{spread([x['collapsed']['B_1plus']['R0'] for x in sets])} |")
    return "\n".join(lines + recurrent) + "\n"


def write_archive(generator, repetition, path, n=N_READS):
    """A synthetic archive with the nine member paths of the published one: the (-) data set in QTminusbyQT_NNN, the
    (+) data set in QTplusbyQT_defhex, the other five processed files empty."""
    filled = {"QTminusbyQT_NNN": "minus", "QTplusbyQT_defhex": "plus"}
    content = {R.REFERENCE_MEMBERS[s]: f">{s}\n{CORRECT[s]}\n" for s in STRANDS}
    for name in R.SELF_FILES:
        records = generate(generator, filled[name], repetition, n) if name in filled else []
        content[f"{R.PROCESSED}/{name}.fasta"] = "".join(f">{generator}{repetition}_{k}\n{r}\n"
                                                         for k, r in enumerate(records, 1))
    with zipfile.ZipFile(path, "x") as z:
        for name, text in content.items():
            info = zipfile.ZipInfo(name, date_time=(2020, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, text.encode("ascii"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    r = sub.add_parser("run")
    r.add_argument("--out", required=True)
    r.add_argument("--jobs", type=int, default=1)
    s = sub.add_parser("summary")
    s.add_argument("run_dir")
    a = sub.add_parser("archive")
    a.add_argument("generator", choices=GENERATORS)
    a.add_argument("repetition", type=int)
    a.add_argument("out")
    args = ap.parse_args(argv)
    if args.what == "run":
        run(args.out, jobs=args.jobs)
    elif args.what == "summary":
        print(summary(args.run_dir), end="")
    else:
        write_archive(args.generator, args.repetition, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
