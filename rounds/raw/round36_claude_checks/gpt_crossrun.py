"""Round 36: his whole program and the compiled engine on seven synthetic files made after his program arrived.

    python3 -I gpt_crossrun.py REPOSITORY W OUTDIR

Writes OUTDIR/data.tsv (his input format), runs his program on it with 999 draws, with and without --hold-hexamer,
recomputes every reported number with the compiled engine (its own random draws) and prints both side by side.
Seven files with the strands of the seven real files and, per file, the single rate that reproduces the published
perfect share; 1,000 reads each; a planted share of 3% in syn2 and syn6 only. No real read is used.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402

repo, work, out = Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]).resolve()
program = repo / "rounds/raw/round35_gpt_files/round36_independent_conditional_sampler.py"
engine = K.Engine(repo, work)
FILES = (("syn1", "minus", 0.0376, 0.0), ("syn2", "minus", 0.0397, 0.03), ("syn3", "minus", 0.0481, 0.0),
         ("syn4", "minus", 0.0527, 0.0), ("syn5", "plus", 0.0428, 0.0), ("syn6", "plus", 0.0371, 0.03),
         ("syn7", "plus", 0.0184, 0.0))
BITS = np.arange(45, dtype=np.uint64)

out.mkdir(parents=True, exist_ok=True)
data, lines = {}, []
for name, strand, rate, planted in FILES:
    mask, letters = engine.reads(strand, np.random.default_rng(K.seed_of("cross", name)), 1000, rate=rate,
                                 planted=planted)
    data[name] = (strand, mask, letters)
    hit = ((mask[:, None] >> BITS) & 1).astype(bool)
    lines += [f"{name}\t{strand}\t" + "".join("ACGT"[l] if h else "-" for h, l in zip(hrow, lrow))
              for hrow, lrow in zip(hit, letters)]
(out / "data.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

runs = {held: subprocess.Popen([sys.executable, "-I", str(program), str(out / "data.tsv"), "--draws", "999", "--out",
                                str(out / f"gpt_{held}.json")] + (["--hold-hexamer"] if held == "held" else []),
                               cwd=out) for held in ("moved", "held")}
for held, process in runs.items():
    assert process.wait() == 0, held

for held in ("moved", "held"):
    his = json.loads((out / f"gpt_{held}.json").read_text(encoding="utf-8"))
    print(f"\nhexamer {held}; 999 draws; compiled engine with independent draws")
    print(f"{'file':5s} {'set':10s} {'reads':>6s} {'C observed':>11s} {'same':>5s} {'null mean: his / mine':>22s} "
          f"{'z':>5s} {'null SD':>13s} {'95th':>13s} {'p joint: his / mine':>20s}")
    mine_p = {}
    for group in his["groups"]:
        name, strand = group["file_id"], group["strand"]
        _, mask, letters = data[name]
        ratios, _, _, sizes = engine.states(strand, mask, letters, K.seed_of("cross-chain", name, held), 999,
                                            hold_hexamer=held == "held")
        c = ratios[:, :, 0] - np.maximum(ratios[:, :, 1], ratios[:, :, 2])
        mine_p[name] = K.rules(ratios)["gpt"]
        anchor = int(engine.select(strand, mask, letters, 0).sum())
        counts_equal = (anchor == group["n_anchor_observed"] and int(sizes[0]) == group["n_model_observed"])
        for s, label in enumerate(("S0-model", "S0-anchor")):
            theirs = group["summaries"][label]
            draws = c[1:, s]
            se = np.sqrt((theirs["null_sd"] ** 2 + draws.std(ddof=1) ** 2) / 999)
            print(f"{name:5s} {label:10s} {theirs['n_observed']:6d} {theirs['C_observed']:11.5f} "
                  f"{str(counts_equal and abs(theirs['C_observed'] - c[0, s]) < 1e-9):>5s} "
                  f"{theirs['null_mean']:10.4f} / {draws.mean():7.4f} {(theirs['null_mean'] - draws.mean()) / se:5.1f} "
                  f"{theirs['null_sd']:.4f}/{draws.std(ddof=1):.4f} {theirs['null_q95']:.3f}/{np.quantile(draws, 0.95):.3f} "
                  + (f"{group['p_joint_two_sets_sign_constrained']:9.3f} / {mine_p[name]:.3f}" if s == 0 else ""))
    adjusted = {a["file_strand"].split("/")[0]: a for a in his["global_familywise"]["adjusted"]}
    order = sorted(mine_p, key=mine_p.get)
    running, holm = 0.0, {}
    for rank, name in enumerate(order):
        running = max(running, min(1.0, (7 - rank) * mine_p[name]))
        holm[name] = running
    print("Holm over the seven files, rejected at 0.05: his " +
          (", ".join(n for n in sorted(adjusted) if adjusted[n]["reject_at_0.05"]) or "none") +
          "; compiled " + (", ".join(n for n in sorted(holm) if holm[n] <= 0.05) or "none"))
    print(f"his run: {his['elapsed_seconds']:.0f} s")
