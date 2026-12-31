"""Round 37: what the round-36 decision code returns for inputs that have no test (GPT asks for NOT ESTIMABLE).

    python3 -I degenerate.py REPOSITORY

ratios[states, set, frame]; state 0 is the observed one; 1000 states, so the smallest possible p is 0.001.
"""
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(sys.argv[1]).resolve() / "rounds/raw/round36_claude_checks"))
from proposed_rule import proposed  # noqa: E402

warnings.filterwarnings("ignore")
rng = np.random.default_rng(1)
plain = 1 + 0.05 * rng.standard_normal((1000, 2, 3))
cases = {"ordinary draws": plain,
         "every state identical (nothing can move)": np.ones((1000, 2, 3)),
         "one set empty (ratios are 0/0)": np.where(np.arange(2)[None, :, None] == 0, np.nan, plain),
         "a frame with no pair in any state": np.where(np.arange(3)[None, None, :] == 1, 0.0, plain)}
for name, ratios in cases.items():
    p, direction = proposed(ratios)
    print(f"{name:42s} p = {p:.3f}  direction {direction}")
