"""Separate local adapter to pinned, unmodified MIT-licensed author code."""
import hashlib
import json
from pathlib import Path
import sys

input_path, output_path, mode, kval, tval, seed, *dependency_path = sys.argv[1:]
if dependency_path:
    sys.path.insert(1, dependency_path[0])

base = Path(__file__).resolve().parent
provenance = json.loads((base / "PROVENANCE.json").read_text())
for name, expected in provenance["files"].items():
    if hashlib.sha256((base / name).read_bytes()).hexdigest() != expected:
        raise RuntimeError("Pinned PRETSA source was modified")

import numpy as np
import pandas as pd
from pretsa import Pretsa
from pretsa_star import Pretsa_star


class SingleVariantCompatibleStar(Pretsa_star):
    """Define the unused nearest-other distance for the one-variant case.

    Upstream min(empty) otherwise errors before checking an already safe log.
    With multiple variants, delegate unchanged to the pinned implementation.
    """
    def _calculateMinDistances(self, matrix):
        if len(matrix) == 1:
            sequence = next(iter(matrix))
            return {sequence: 0}, {sequence: sequence}
        return super()._calculateMinDistances(matrix)

np.random.seed(int(seed))
data = pd.read_csv(input_path, dtype={"Case ID": str, "Activity": str})
if mode == "pretsa":
    engine = Pretsa(data)
else:
    engine = SingleVariantCompatibleStar(data, greedy=(mode == "bf_pretsa"))
engine.runPretsa(int(kval), float(tval))
output = engine.getPrivatisedEventLog()
output.to_csv(output_path, index=False)
