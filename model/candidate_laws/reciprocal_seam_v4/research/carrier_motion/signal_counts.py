"""Sample the two receivers together, fit separately, bound projection ranks.

The simulated observations are compressed draws of the 49 possible pairs
of clock reports. The calibration table is exact. No input success flag
and no record of a failed mark's private answer is available.
"""

import json
from fractions import Fraction as F
from math import exp, isqrt

import numpy as np

from . import contrast_bounds as box
from . import kinematic_bounds as cb
from . import signal_reader as sr
from .registration import digest

SEED = 202612161
TRIALS = 2**44
PILOTS = ("E5", "F5", "F3")
CASES = (0, 1, 2, 3, 4, 5, 6)
SETTINGS = [f"{i}.{n}" for i in CASES for n in (3, 7)]


def sample(source, trials, rng):
    # Conditional multinomial sampling uses the same tape for both readers.
    return rng.multinomial(trials, source.ravel() / source.sum()).reshape(source.shape)


def estimate(inverse, row, trials, slots, *, signed_only=False):
    observed = np.array([F(int(row[i]), trials) for i in slots], dtype=object)

    # For a count k, N times the binary divergence exceeds 32 outside
    # this interval. The last term covers rounding of the joint law.
    tol = np.array(
        [F(64 + 8 * (isqrt(int(row[i])) + 1), trials) + F(1, 10**12) for i in slots],
        dtype=object,
    )

    def weighted(weights):
        return box.ball(observed @ weights, abs(weights) @ tol)

    if signed_only:
        return weighted(inverse[:, 3])
    pair = weighted(inverse[:, 2] + inverse[:, 3])
    diff = weighted(inverse[:, 2] - inverse[:, 3])
    return diff / pair


def solve(cal, end, slots):
    matrix = np.vectorize(F, otypes=[object])(sr.local(cal, end)[1:, slots])
    # For six opportunities fit all columns by least squares. This
    # projection uses the calibration tables only.
    inverse = matrix.T @ cb.inverse(matrix @ matrix.T)
    assert np.array_equal(matrix @ inverse, np.eye(4))
    return inverse


def reports(cal, tapes, end, trials, slots=sr.SLOTS):
    inverse = solve(cal, end, slots)
    local = sr.local(tapes, end)
    projected = [
        [estimate(inverse, row, trials, slots) for row in panel] for panel in local
    ]
    starts = [projected[2 * k] for k in (0, 4, 5, 6)]
    displacement = [
        [x - y for x, y in zip(projected[2 * k + 1], projected[2 * k], strict=True)]
        for k in range(4)
    ]
    volumes = [box.det_box(corners) for corners in (starts, displacement)]
    return {
        "max_half_width": float(
            max((z.hi - z.lo) / 2 for row in projected for z in row)
        ),
        "position": volumes[0].report(),
        "displacement": volumes[1].report(),
    }


def run():
    meta, cal, (raw,) = sr.load()
    names = meta["panels"][0]
    gen = np.random.default_rng(SEED)
    tapes = np.stack(
        [
            [
                sample(raw[0, names.index(a), names.index(b)], TRIALS, gen)
                for b in PILOTS
            ]
            for a in SETTINGS
        ]
    )
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "source_sha256": digest(sr.SOURCE),
        "seed": SEED,
        "trials_per_pair": TRIALS,
        "left": SETTINGS,
        "right": PILOTS,
        "calibrated_slots": [i + 1 for i in sr.SLOTS],
        "risk_bound": 2 * len(SETTINGS) * len(PILOTS) * 2 * 6 * exp(-32),
        "clocks": [reports(cal, tapes, k, TRIALS) for k in [0, 1]],
        "all_six": [reports(cal, tapes, k, TRIALS, tuple(range(6))) for k in (0, 1)],
        "counts": tapes.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
