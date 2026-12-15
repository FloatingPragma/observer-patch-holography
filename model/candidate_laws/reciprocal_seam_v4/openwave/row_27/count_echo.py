"""Compare three full causal interval counts at a calibrated central relay."""

from hashlib import sha256
import json
from math import cosh, log, tanh
from pathlib import Path

import numpy as np

from ..row_26 import diamond_capacity as archive

OUT = Path(__file__).with_suffix(".json")
DISTANCE = log(2)
ERROR = 0.02


def ratio(first, second, whole):
    if min(first, second, whole) <= 0:
        raise ValueError("All three volumes must be positive")
    return whole**0.25 / (first**0.25 + second**0.25)


def volume(x):
    """Divide out the common (8 pi / 3) R^4."""
    return log(cosh(x)) - tanh(x) ** 2 / 2


def static(x, y):
    return ratio(volume(x), volume(y), volume(x + y))


def gates(e):
    if not 0 <= e < 1:
        raise ValueError("Relative error must be in [0,1)")
    gain = ((1 + e) / (1 - e)) ** 0.25
    lo, hi = DISTANCE - ERROR, DISTANCE + ERROR
    return dict(
        inertial_flat=[1 / gain, gain],
        static=[static(hi, hi) / gain, static(lo, lo) * gain],
    )


def report():
    small, large = map(archive.shells, archive.FILES)
    np.testing.assert_array_equal(small, large[: len(small)])
    controls = []
    for s in (8, 512):
        m = archive.CENTRE
        counts = [
            archive.interval(small, s, m - s),
            archive.interval(small, s, m + s),
            archive.interval(small, 2 * s, m),
        ]
        controls.append(
            dict(
                clock=[m - 2 * s, m, m + 2 * s],
                inclusive_counts=counts,
                ratio=round(ratio(*counts), 10),
            )
        )
    return dict(
        conditional_half_trip=round(DISTANCE, 10),
        half_trip_absolute_error=ERROR,
        nominal_static=round(static(DISTANCE, DISTANCE), 10),
        relative_error_gates={
            str(e): {
                name: [round(x, 10) for x in pair] for name, pair in gates(e).items()
            }
            for e in (0, 0.05, 0.15)
        },
        measured_prompt_trips=None,
        observer_0_untagged_controls=controls,
        cubic_equal_steps=round(ratio(1, 1, 8), 10),
        manifest_and_journal_sha256={str(k): list(v) for k, v in archive.FILES.items()},
        diamond_capacity_sha256=sha256(archive.OUT.read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
