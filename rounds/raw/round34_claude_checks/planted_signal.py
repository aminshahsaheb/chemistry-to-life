"""Round 34: what the sign condition R0 > 1 does to a true triplet-aligned excess, set by set.

    python3 -I planted_signal.py REPOSITORY W/edit_cost.so          (R0 and C, the whole grid)
    python3 -I planted_signal.py REPOSITORY W/edit_cost.so --z      (Z_C with 199 draws in four cells, 3 data sets each)

Synthetic reads: independent substitutions at rate q in the 45 window positions, and in a fraction f of the reads two
positions of one randomly chosen triplet block substituted as well. N = 50,000, 5 data sets per cell. Only R0 and
C = R0 - max(R1, R2) are computed in the grid (no draws); --z adds GPT's Z_C in four cells. A diagnostic written after GPT's definition was received, not a
registered run.
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N_READS, REPS, RATES, FRACTIONS = 50_000, 5, (0.005, 0.02, 0.05), (0.0, 0.002, 0.005, 0.01, 0.02, 0.05)
BLOCKS = {"minus": [3 * b for b in range(15)],                                    # first window column of each block
          "plus": [3 * b for b in range(7)] + [27 + 3 * b for b in range(6)]}     # the hexamer [21, 27) has none
PAIRS = np.array([(0, 1), (0, 2), (1, 2)])


Z_CELLS = (("minus", 0.02, 0.005), ("minus", 0.05, 0.01), ("minus", 0.05, 0.02), ("plus", 0.05, 0.01))


def one(job):
    repo, lib, strand, q, f, rep, draws = job
    sys.path.insert(0, str(HERE))
    import null_through_selection as N
    S, W, so = N.load(repo, lib)
    rng = np.random.default_rng(N.seed_of("signal", strand, q, f, rep))
    ref, reads, hit = N.draw_products(S, strand, q, N_READS, rng)
    at = np.flatnonzero(rng.random(N_READS) < f)
    start = rng.choice(np.array(BLOCKS[strand]), size=len(at))
    for offset in PAIRS[rng.integers(0, 3, size=len(at))].T:                      # the two positions of the pair
        col = start + offset
        new = at[~hit[at, col]]
        c = col[~hit[at, col]]
        reads[new, 13 + c] = (ref[13 + c] + rng.integers(1, 4, size=len(c))) % 4
        hit[new, c] = True
    model, anchor = N.memberships(so, ref, reads, hit)
    out = {}
    for name, keep in (("all", np.ones(N_READS, bool)), ("S0-model", model), ("S0-anchor", anchor)):
        if draws:
            z = N.z_of(W, hit[keep], strand, draws, rng)
            out[name] = (z["R0"], z["C"], z["Z"])
        else:
            out[name] = N.contrast(W, hit[keep], strand)
    return (strand, q, f), out


if __name__ == "__main__":
    repo, lib = str(Path(sys.argv[1]).resolve()), str(Path(sys.argv[2]).resolve())
    names = ("all", "S0-model", "S0-anchor")
    if "--z" in sys.argv:
        jobs = [(repo, lib, s, q, f, rep, 199) for s, q, f in Z_CELLS for rep in range(3)]
    else:
        jobs = [(repo, lib, s, q, f, rep, 0) for s in BLOCKS for q in RATES for f in FRACTIONS for rep in range(REPS)]
    with Pool(2) as pool:
        results = pool.map(one, jobs, chunksize=1)
    cells = {}
    for key, out in results:
        cells.setdefault(key, []).append(out)
    if "--z" in sys.argv:
        print("strand  rate  planted  set         mean R0  mean C   Z_C min  Z_C max  R0>1 (of 3)")
        for (strand, q, f), data in cells.items():
            for n in names:
                v = np.array([d[n] for d in data])
                print(f"{strand:6s} {q:5.3f}  {f:5.3f}    {n:10s}  {v[:, 0].mean():6.3f}  {v[:, 1].mean():+6.3f}  "
                      f"{v[:, 2].min():+7.2f}  {v[:, 2].max():+7.2f}  {int((v[:, 0] > 1).sum())}/3")
        sys.exit()
    print("strand  rate  planted |        all              S0-model            S0-anchor      | R0>1 and C>0 (of 5)")
    print("                      |     R0      C        R0      C           R0      C        |  all  model  anchor")
    for (strand, q, f), data in cells.items():
        mean = {n: [np.mean([d[n][i] for d in data]) for i in (0, 1)] for n in names}
        passed = [sum(d[n][0] > 1 and d[n][1] > 0 for d in data) for n in names]
        print(f"{strand:6s} {q:5.3f}  {f:5.3f}   | " + "   ".join(f"{mean[n][0]:6.3f} {mean[n][1]:+6.3f}" for n in names)
              + f"   |  {passed[0]}/5   {passed[1]}/5    {passed[2]}/5")
