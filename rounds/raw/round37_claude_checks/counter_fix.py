"""Round 37: what the no-op moves of swap_full() are, and what two repairs do to a run with the same seed.

    python3 -I counter_fix.py REPOSITORY W

W is an empty work directory (three libraries are compiled there). Synthetic reads only.

original:     rule_engine.c as recorded.
skip:         the line GPT proposes (round-36 reply): skip the move before anything changes.
count-only:   the move is made as before; it is only not counted when it changes nothing.
"""
import ctypes
import subprocess
import sys
from pathlib import Path

import numpy as np

repo, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
checks = repo / "rounds/raw/round36_claude_checks"
sys.path.insert(0, str(checks))
import common as K  # noqa: E402

source = (checks / "rule_engine.c").read_text()
source = source.replace('"../round35_claude_checks/conditional_engine.c"',
                        f'"{repo / "rounds/raw/round35_claude_checks/conditional_engine.c"}"')
LINE = "        uint8_t x = l1[j1], y = l2[j2];\n"
COUNT = "            accepted++;\n"
head, body = source.split("long swap_full(")
body, tail = body.split("/* blocks[f * W + i]")
assert body.count(LINE) == 1 and body.count(COUNT) == 1
VARIANTS = {
    "original": body,
    "skip": body.replace(LINE, LINE + "        if (j1 == j2 && x == y) continue;\n"),
    "count-only": body.replace(COUNT, "            accepted += !(j1 == j2 && x == y);\n"),
}
libraries = {}
for name, variant in VARIANTS.items():
    c = work / f"{name}.c"
    c.write_text(head + "long swap_full(" + variant + "/* blocks[f * W + i]" + tail)
    so = work / f"{name}.so"
    subprocess.run(["gcc", "-O3", "-mpopcnt", "-shared", "-fPIC", "-w", "-o", str(so), str(c)], check=True)
    lib = ctypes.CDLL(str(so))
    lib.swap_full.restype = ctypes.c_long
    lib.swap_full.argtypes = [ctypes.c_long, ctypes.c_int] + [ctypes.c_void_p] * 5 + [ctypes.c_int, ctypes.c_void_p]
    lib.set_sites.argtypes = [ctypes.c_int] + [ctypes.c_void_p] * 3
    libraries[name] = lib

# the engine of round 36 (read selection and the site lists)
subprocess.run(["gcc", "-O3", "-mpopcnt", "-shared", "-fPIC", "-w", "-o", str(work / "rule.so"),
                str(checks / "rule_engine.c")], check=True)
engine = K.Engine(repo, work)
bits = np.arange(45, dtype=np.uint64)

for strand in ("minus", "plus"):
    ref = engine.geometry[strand][0]
    cover, need, letters_ = engine.sites[strand]
    print(f"{strand}: {len(cover)} patterns that write a second primer site (the array holds 160)")
    for profile in (0.0, 0.7, 1.2):
        mask, letters = engine.reads(strand, np.random.default_rng(K.seed_of("counter", strand, profile)), 20000,
                                     rate=0.048, profile=profile)
        keep = engine.select(strand, mask, letters, 0)
        mask, letters = mask[keep], letters[keep]
        start = ((mask[:, None] >> bits) & 1).astype(bool)
        entries = int(start.sum())
        steps = 2 * entries
        out = {}
        for name, lib in libraries.items():
            lib.set_sites(len(cover), K.ptr(cover), K.ptr(need), K.ptr(letters_))
            owner, pos = np.nonzero(start)
            owner, pos = np.ascontiguousarray(owner, np.int32), np.ascontiguousarray(pos, np.uint8)
            m, l = np.ascontiguousarray(mask.copy()), np.ascontiguousarray(letters.copy())
            seed = ctypes.c_uint64(12345)
            accepted = lib.swap_full(steps, entries, K.ptr(owner), K.ptr(pos), K.ptr(m), K.ptr(l), K.ptr(ref), 0,
                                     ctypes.byref(seed))
            now = ((m[:, None] >> bits) & 1).astype(bool)
            out[name] = (accepted, m, l, int((now & ~start).sum()) / entries)
        counted, changed = out["original"][0], out["count-only"][0]
        same = lambda a: bool(np.array_equal(out["original"][1], out[a][1]) and np.array_equal(out["original"][2], out[a][2]))
        print(f"  position spread {profile}: {len(mask)} reads, {entries} substitutions, {steps} steps; accepted "
              f"{counted} as recorded, {changed} that change the matrix (no-ops {100 * (counted - changed) / counted:.2f}% "
              f"of the count)")
        print(f"    same seed, final matrix identical to the recorded engine: count-only {same('count-only')}, "
              f"skip {same('skip')}; share of substitutions on a new (read, position): "
              + ", ".join(f"{name} {out[name][3]:.3f}" for name in out))
