"""Round 36: two questions at the sizes of the seven files, on synthetic reads only.

    python3 -I real_sizes.py REPOSITORY W {centre | effect [SHARE SETS] | gate [SHARE ...]}

Read numbers and one substitution rate per file come from the published aggregate counts of Track A
(analysis/results/TRACK_A_RESULT_run1.md: reads kept by the authors' filter and their perfect share). Positions get a
lognormal spread that is assumed, not measured.

centre: where does the conditional null put C, in units of its own spread, at these sizes? A rule that asks for C > 0
        behaves differently when the null centre of C is far from 0.
effect: a planted share f of reads with two further substitutions in one triplet; z = (C - null mean) / null SD of the
        S0-anchor set. The smallest share detected with 80% power at p <= 0.05/7 is estimated as
        f * (2.450 + 0.842) / mean z, using that z grows in proportion to f.
        The first run (f = 0.1%, 3 data sets per file) was stopped: at that share z is as small as its own noise (mean z
        -0.07 for one file), so the estimate meant nothing (real_effect_f001_stopped.txt). Run again with f = 0.5% and
        2 data sets, chosen after seeing that; the seconds per draw of this second run are not for costing, because
        extra_rules.py ran beside it.
gate:   added after `centre` had shown null centres many SD from 0: one file of that run (same positions, so the same
        centre), with and without a planted share. What do the three rules of common.scores() report, per set?
"""
import re
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402

repo, work, mode = Path(sys.argv[1]).resolve(), sys.argv[2], sys.argv[3]
engine = K.Engine(repo, work)
found = re.findall(r"\| `(QT\w+)` \| (\w+) \| \d+ \| (\d+) \| [\d.]+ \| \d+ \| ([\d.]+) \|",
                   (repo / "analysis/results/TRACK_A_RESULT_run1.md").read_text(encoding="utf-8"))
assert len(found) == 7
files = [(name, "minus" if "minus" in name else "plus", int(reads), 1 - float(share) ** (1 / 45))
         for name, _, reads, share in found]


def run(strand, n, rate, label, draws, profile, quality, planted):
    rng = np.random.default_rng(K.seed_of("real", label))
    mask, letters = engine.reads(strand, rng, n, rate=rate, profile=profile, quality=quality, planted=planted)
    start = time.time()
    ratios, _, _, sizes = engine.states(strand, mask, letters, K.seed_of("real-chain", label), draws)
    seconds = (time.time() - start) / (draws + 1)
    c = ratios[:, :, 0] - np.maximum(ratios[:, :, 1], ratios[:, :, 2])
    return ratios, c, c[1:].mean(0), c[1:].std(0, ddof=1), seconds


if mode == "centre":
    print("null centre of C divided by its null SD, 40 draws; S0-model / S0-anchor. Rank of a rule asking C > 0:")
    print("P(C > 0) is the share of draws with C > 0.\n")
    print(f"{'positions, reads':22s} {'file':20s} {'reads':>7s} {'centre/SD':>13s} {'P(C>0)':>11s} "
          f"{'mean R0 R1 R2 of the draws (anchor)':>38s}")
    for profile, quality, what in ((0.7, 0.0, "uneven"), (1.2, 1.0, "very uneven + quality")):
        for name, strand, n, rate in files:
            ratios, c, mean, sd, _ = run(strand, n, rate, f"centre {what} {name}", 40, profile, quality, 0.0)
            z = mean / sd
            share = (c[1:] > 0).mean(0)
            r = ratios[1:, 1].mean(0)
            print(f"{what:22s} {name:20s} {n:7d} {z[0]:6.2f} {z[1]:6.2f} {share[0]:5.0%} {share[1]:5.0%} "
                  f"{r[0]:14.4f} {r[1]:7.4f} {r[2]:7.4f}", flush=True)
elif mode == "gate":
    name, strand, n, rate = files[0]
    print(f"{name}: {n} reads, rate {rate:.2%}, positions as in `centre uneven`; 99 draws\n")
    print(f"{'f':>6s} {'set':10s} {'C observed':>10s} {'null mean':>9s} {'(C-mean)/SD':>11s} "
          f"{'p gpt':>7s} {'p no-gate':>9s} {'p centred':>9s}")
    # default shares, then larger ones added after the first two had given z below 2
    for f in [float(x) for x in sys.argv[4:]] or (0.0, 0.001, 0.002):
        rng = np.random.default_rng(K.seed_of("real", f"centre uneven {name}"))
        mask, letters = engine.reads(strand, rng, n, rate=rate, profile=0.7, planted=f)
        ratios = engine.states(strand, mask, letters, K.seed_of("gate-chain", name, f), 99)[0]
        c = ratios[:, :, 0] - np.maximum(ratios[:, :, 1], ratios[:, :, 2])
        for s, label in enumerate(("S0-model", "S0-anchor", "both")):
            p = K.rules(ratios if label == "both" else ratios[:, s:s + 1])
            values = ("" if label == "both" else
                      f"{c[0, s]:10.5f} {c[1:, s].mean():9.5f} {(c[0, s] - c[1:, s].mean()) / c[1:, s].std(ddof=1):11.2f}")
            print(f"{f:6.2%} {label:10s} {values:32s} {p['gpt']:7.2f} {p['no-gate']:9.2f} {p['centred']:9.2f}", flush=True)
else:
    share = float(sys.argv[4]) if len(sys.argv) > 4 else 0.001
    sets = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    skip = int(sys.argv[6]) if len(sys.argv) > 6 else 0  # files already done before the worker was restarted
    if not skip:
        print(f"uneven positions (lognormal 0.7), 30 draws; planted share f; z of S0-anchor over {sets} data sets per cell\n")
        print(f"{'file':20s} {'reads':>7s} {'rate':>6s} {'f':>7s} {'mean z':>7s} {'z range':>15s} "
              f"{'f for 80% power':>15s} {'s per draw':>10s}")
    total = 0.0
    for name, strand, n, rate in list(files)[skip:]:
        f = share
        zs, secs = [], []
        for rep in range(sets):
            _, c, mean, sd, seconds = run(strand, n, rate, f"effect {name} {rep}", 30, 0.7, 0.0, f)
            zs.append((c[0, 1] - mean[1]) / sd[1])
            secs.append(seconds)
        total += np.mean(secs)
        need = f * (2.450 + 0.842) / np.mean(zs) if np.mean(zs) > 2 else float("nan")
        print(f"{name:20s} {n:7d} {rate:6.2%} {f:7.2%} {np.mean(zs):7.2f} {min(zs):7.2f} {max(zs):7.2f} "
              f"{need:15.3%} {np.mean(secs):10.2f}", flush=True)
    if not skip:
        print(f"\nseven files, one chain per file for both sets: {10_000 * total / 3600:.1f} core-hours "
              f"for 9,999 draws, {1000 * total / 3600:.1f} for 999")
