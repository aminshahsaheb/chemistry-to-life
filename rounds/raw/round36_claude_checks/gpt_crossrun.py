"""Round 36: his program and the compiled engine on synthetic files made after his program arrived.

    python3 -I gpt_crossrun.py REPOSITORY W OUTDIR

His program aligns every new row in Python (4 ms per proposed move at 1,000 reads), so the run first committed
(seven files of 1,000 reads, 999 draws, the program as it is) did not finish one file in 30 minutes and was stopped.
Two runs replace it:

1. identity: the program as it is, and the same program with its row_selection_cached() replaced by the compiled rule
   (which agrees with it and with classify() in gpt_checks.py selection), same seed, three files of 40 reads and 99
   draws. The two outputs must be equal in every number.
2. cross-run: seven files with the strands of the seven real files and, per file, the single rate that reproduces the
   published perfect share; 1,000 reads each; a planted share of 3% in syn2 and syn6 only; 999 draws; with and without
   --hold-hexamer; his program with the replaced function. Every reported number is recomputed by the compiled engine
   with its own random draws.

No real read is used.
"""
import ctypes
import functools
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402

repo, work = Path(sys.argv[1]).resolve(), str(Path(sys.argv[2]).resolve())
program = repo / "rounds/raw/round35_gpt_files/round36_independent_conditional_sampler.py"
engine = K.Engine(repo, work)


def launch(arguments):
    """Run his main() with his selection function replaced by the compiled rule."""
    spec = importlib.util.spec_from_file_location("gpt_sampler", program)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    rule = engine.so.full_rule
    rule.restype = ctypes.c_int
    rule.argtypes = [ctypes.c_uint64, ctypes.c_char_p, ctypes.c_void_p, ctypes.c_int]
    current = [None]

    @functools.lru_cache(maxsize=250_000)
    def compiled(strand, row):
        if current[0] != strand:
            engine.set_sites(strand)
            current[0] = strand
        mask, letters = 0, bytearray(45)
        for j, code in enumerate(row):
            if code >= 0:
                mask |= 1 << j
                letters[j] = code
        ref = K.ptr(engine.geometry[strand][0])
        anchor = bool(rule(mask, bytes(letters), ref, 0))
        model = anchor and bool(rule(mask, bytes(letters), ref, 1))
        return anchor, model, "in" if anchor else "gap_cheaper"

    module.row_selection_cached = compiled
    sys.argv = [str(program)] + arguments
    module.main()


if sys.argv[3] == "--launch":
    launch(sys.argv[4:])
    sys.exit()
out = Path(sys.argv[3]).resolve()
FILES = (("syn1", "minus", 0.0376, 0.0), ("syn2", "minus", 0.0397, 0.03), ("syn3", "minus", 0.0481, 0.0),
         ("syn4", "minus", 0.0527, 0.0), ("syn5", "plus", 0.0428, 0.0), ("syn6", "plus", 0.0371, 0.03),
         ("syn7", "plus", 0.0184, 0.0))
BITS = np.arange(45, dtype=np.uint64)

out.mkdir(parents=True, exist_ok=True)
swapped = [sys.executable, "-I", str(Path(__file__).resolve()), str(repo), work, "--launch"]


def write(path, files, reads):
    data, lines = {}, []
    for name, strand, rate, planted in files:
        mask, letters = engine.reads(strand, np.random.default_rng(K.seed_of("cross", name, reads)), reads, rate=rate,
                                     planted=planted)
        data[name] = (strand, mask, letters)
        hit = ((mask[:, None] >> BITS) & 1).astype(bool)
        lines += [f"{name}\t{strand}\t" + "".join("ACGT"[l] if h else "-" for h, l in zip(hrow, lrow))
                  for hrow, lrow in zip(hit, letters)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return data


write(out / "tiny.tsv", [FILES[0], FILES[4], FILES[5]], 40)
tiny = [str(out / "tiny.tsv"), "--draws", "99", "--out"]
processes = [subprocess.Popen([sys.executable, "-I", str(program)] + tiny + [str(out / "tiny_as_is.json")], cwd=out),
             subprocess.Popen(swapped + tiny + [str(out / "tiny_swapped.json")], cwd=out)]
assert all(p.wait() == 0 for p in processes)
a, b = (json.loads((out / f"tiny_{x}.json").read_text(encoding="utf-8")) for x in ("as_is", "swapped"))
seconds = a.pop("elapsed_seconds"), b.pop("elapsed_seconds")
print(f"identity: program as it is and with the compiled rule, 3 files x 40 reads, 99 draws, same seed: outputs "
      f"equal: {a == b} ({seconds[0]:.0f} s and {seconds[1]:.0f} s)", flush=True)

data = write(out / "data.tsv", FILES, 1000)
runs = {held: subprocess.Popen(swapped + [str(out / "data.tsv"), "--draws", "999", "--out",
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
