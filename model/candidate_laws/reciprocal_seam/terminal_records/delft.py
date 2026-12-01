"""Recount the external Delft electron-spin experiment using its published trial rule."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.stats import binom


ZIP_SHA256 = "c28eb0f075759aef620a0b2e00a70fd675ce712bc8214d11c103f5a3d29492c0"


def event_ready(c1, t1, c2, t2, excited, invalid):
    """Author's cuts at the herald and the two station-validity monitors."""
    starts = (5426350, 5425700)
    if c1 not in (0, 1) or c2 not in (0, 1):
        raise ValueError("Invalid click channel")
    return (c1 != c2 and 0 <= t1-starts[c1] < 52450 and 0 <= t2-starts[c2]-250000 < 52450
            and all(v == 0 for v in excited) and all(v == 0 or v > 250 for v in invalid))


def recount(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != ZIP_SHA256:
        raise ValueError("Expected the authors' original 2015 data.zip")
    bins = np.zeros((2, 2, 2, 2), dtype=int)
    attempts = 0
    with ZipFile(io.BytesIO(raw)) as archive, archive.open("bell_open_data.txt") as stream:
        for row in csv.reader(io.TextIOWrapper(stream, encoding="ascii")):
            attempts += 1
            _, _, t1, c1, t2, c2, a, b, _, _, ra, rb, ea, eb, ia, ib = map(int, row[1:])
            if a not in (0, 1) or b not in (0, 1):
                raise ValueError("Unexpected analyzer setting")
            if event_ready(c1, t1, c2, t2, (ea, eb), (ia, ib)):
                # Zero and late readout times are assigned the minus outcome.
                bins[a, b, int(10620 < ra <= 14320), int(10620 < rb <= 14320)] += 1
    return {"recorded_two_photon_attempts": attempts, **statistics(bins)}


def statistics(bins):
    if bins.shape != (2, 2, 2, 2) or bins.dtype.kind not in "ui" or np.any(bins < 0):
        raise ValueError("Four setting pairs with nonnegative integer outcome counts are required")
    if np.min(bins.sum(axis=(2, 3))) == 0:
        raise ValueError("Unobserved setting pair")
    trials = int(bins.sum())
    win = sum(int(bins[a, b, x, y]) for a, b, x, y in np.ndindex(bins.shape) if x ^ y == a*b)
    signs = np.array([-1, 1])
    correlations = (signs @ bins @ signs) / bins.sum(axis=(2, 3))
    score = float(correlations.sum() - 2*correlations[1, 1])
    # Supplementary section N includes the published input bias allowance.
    tau = 2*5.4e-6
    local_win = .75 + 3*(tau + tau**2)
    ideal_win = (1 + 1/math.sqrt(2))/2
    return {"enrolled": trials, "wins": win,
            "setting_outcome_counts_minus_plus": bins.tolist(), "score": score,
            "published_local_null_upper_tail": float(binom.sf(win-1, trials, local_win)),
            "ideal_independent_singlet_lower_tail": float(binom.cdf(win, trials, ideal_win))}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data_zip", type=Path)
    print(json.dumps(recount(cli.parse_args().data_zip), indent=2, allow_nan=False))
