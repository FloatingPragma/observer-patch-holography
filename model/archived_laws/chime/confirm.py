"""Fresh repeats of the low-band discrepancies. Names and counts frozen before running."""

import json
import numpy as np
from .acquire import ROOT
from .conditioning import modes
from .observations import followups, analyze_trials


def run(root=ROOT):
    # These are the two intermediate levels where the observed cross moment
    # also missed the exact finite prediction by >2 estimated errors.
    for level, count in ((1, 2048), (2, 512)):
        folder = root / str(level)
        log = json.loads((folder / "home.json").read_text())
        basis = modes(log)
        seed = 110000 + level * 10000
        samples = followups(log, seed, count, basis)
        np.savez_compressed(
            folder / "confirmation.npz", reports=samples, first_seed=seed, lag=2**level
        )
        print(level, analyze_trials(samples, basis, 2**level), flush=True)


if __name__ == "__main__":
    run()
