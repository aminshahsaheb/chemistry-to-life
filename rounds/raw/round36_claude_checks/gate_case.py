"""Round 36: why his program and the compiled engine give different p-values for one file of the cross-run.

    python3 -I gate_case.py REPOSITORY W

Written after gpt_crossrun.py had shown p = 0.380 (his) against 1.000 (compiled) for syn1. Same data, same rule.
Printed for ten independent chain seeds: R0 observed minus the mean R0 over the states, and the p-value of the rule.
The last column, the proposed rule of proposed_rule.py, was added afterwards.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as K  # noqa: E402
from proposed_rule import proposed  # noqa: E402

engine = K.Engine(Path(sys.argv[1]).resolve(), sys.argv[2])
mask, letters = engine.reads("minus", np.random.default_rng(K.seed_of("cross", "syn1", 1000)), 1000, rate=0.0376)
print("seed  R0 - mean R0 (S0-model, S0-anchor)   p gpt   p no-gate   p centred   p proposed")
for seed in range(10):
    ratios = engine.states("minus", mask, letters, K.seed_of("gate", seed), 999)[0]
    gap = ratios[0, :, 0] - ratios[:, :, 0].mean(0)
    p = K.rules(ratios)
    print(f"{seed:4d}  {gap[0]:+.4f} {gap[1]:+.4f}                 {p['gpt']:6.3f} {p['no-gate']:10.3f} {p['centred']:10.3f} {proposed(ratios)[0]:12.3f}")
