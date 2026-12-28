"""Two figures behind round 34.  python3 -I grid_and_cost.py REPOSITORY W/edit_cost.so

1. The error level of the seven files implied by the recorded Track A perfect fractions (authors' filter, real reads,
   no per-read statistic): with independent positions the mean error rate per position is at most
   1 - (perfect / kept)^(1/45), and close to it unless a few positions carry most of the errors. How close is
   shown with uneven profiles drawn as log-normal with sigma 0.7 (the one GPT proposes) and 1.5: for each, the
   mean rate that reproduces the recorded share.
2. The cost of the design of GPT's correction, with the sizes of the real files in its two real-size cells, from the
   per-draw times of feasibility.txt (round 33); and the time of one data set taken through the selection rules.
"""
import re
import sys
import time
from pathlib import Path

import numpy as np

repo = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(repo))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import null_through_selection as N  # noqa: E402

rows = re.findall(r"\| `(QT\w+)` \| (\w+) \| \d+ \| (\d+) \| [\d.]+ \| \d+ \| ([\d.]+) \|",
                  (repo / "analysis/results/TRACK_A_RESULT_run1.md").read_text(encoding="utf-8"))
assert len(rows) == 7
print("file                 strand  D2 reads  perfect/kept  rate at most")
for name, strand, kept, share in rows:
    print(f"{name:20s} {strand:5s} {int(kept):9d}  {float(share):11.4f}  {1 - float(share) ** (1 / 45):10.3%}")

print("\nmean rate that reproduces the share with an uneven profile (2,000 profiles; median and smallest)")
rng = np.random.default_rng(1)
for sigma in (0.7, 1.5):
    for name, strand, kept, share in rows:
        means = []
        for _ in range(2000):
            v = rng.lognormal(0, sigma, 45)
            v /= v.mean()
            lo, hi = 0.0, min(1.0, 0.999 / v.max())                 # bisection on the mean rate
            for _ in range(60):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if np.prod(1 - mid * v) > float(share) else (lo, mid)
            means.append(lo)
        print(f"sigma {sigma}  {name:20s} median {np.median(means):.3%}  smallest {min(means):.3%}")

# GPT: 8 cells, 1000 training + 1000 validation families, 199 inner draws, 7 files, 2 sets; cells 5 and 6 at the real
# D2 sizes, the other six at 50,000 reads. Per-draw seconds: 0.040 at 45,000 reads, 0.43 at 400,000 (one core).
families, draws, sets = 2000, 199, 2
small = 6 * families * 7 * sets * draws * 0.040 * 50 / 45
big = 2 * families * sets * draws * sum(0.43 * int(r[2]) / 400_000 for r in rows)
print(f"\ninner draws alone: six cells of 50,000 reads {small / 3600:,.0f} core-hours, two cells of real size "
      f"{big / 3600:,.0f}, together {(small + big) / 3600:,.0f}")

S, W, so = N.load(str(repo), sys.argv[2])
seconds = {}
for n in (50_000, 400_000):
    start = time.time()
    ref, reads, hit = N.draw_products(S, "minus", 0.05, n, np.random.default_rng(1))
    model, anchor = N.memberships(so, ref, reads, hit)
    for keep in (model, anchor):
        N.contrast(W, hit[keep], "minus")
    seconds[n] = time.time() - start
    print(f"one file through generation, both rules and C for both sets, {n} reads, rate 0.05: {seconds[n]:.2f} s")

# The same eight cells and 2,000 families with no inner draws: mean and SD of C taken over the families themselves.
small = 6 * families * 7 * seconds[50_000]
big = 2 * families * sum(seconds[400_000] * int(r[2]) / 400_000 for r in rows)
print(f"same eight cells without inner draws, every cell timed at rate 0.05: {small / 3600:,.0f} + {big / 3600:,.0f} = "
      f"{(small + big) / 3600:,.0f} core-hours")
