"""Same local exchange spectra, different temporal correlations at a World receiver."""

import json
from math import sqrt

from ... import dynamics as v5
from ...research.holography.common.settled.walk import survey

# c = expectation of the product of the two signs in a block of fresh launches.
MODES = {"repeated": 1, "fresh": 0, "opposite": -1}
LINK = ((0, 1),)


def right(labels, steps, ratio=0):
    """Isolate and release the contact. Count a neutral single on the right."""
    state = v5.launch(labels, [0])
    if ratio:
        assert labels == (4, 0)
        state.update({x: ratio * a for x, a in v5.launch((0, 4), [0]).items()})
        state = {x: a / sqrt(1 + abs(ratio) ** 2) for x, a in state.items()}
    out = v5.distribution(v5.release(state, LINK, steps))
    return float(sum(p for ((_, b), _), p in out.items() if b == 4))


def moments(r, c):
    """Single and within-block double probability of no detector change."""
    a = 0.5 + 1 / (4 * r)
    return a, a * a + c / (16 * r * r)


def tick_rate(a, b):
    s = sqrt(b)
    t = a / s
    return (1 - t * t) / 2 + (
        (1 + t) ** 2 * sqrt(1 - s) + (1 - t) ** 2 * sqrt(1 + s)
    ) / 4


def prediction(r, c):
    a, b = moments(r, c)
    nu = tick_rate(a, b)
    return {
        "arrival": 1 / (2 * r),
        "both_arrive": (1 + c) / (4 * r * r),
        "tick_second": 1 - a / 2 - b / 8,
        "ticks_per_attempt": nu,
        "relative_squared": 2 * nu * nu,
        "two_visit_empty": 1 - 1 / (2 * r),
    }


def report():
    data = {
        "manifest": survey.stream.PIN,
        "departure": [right((4, 0), 1, z) for z in (1j, -1j, 0)],
        "paths": {},
    }
    for key, (homes, priority) in survey.sources().items():
        layers = survey.register(homes, priority)
        rows = []
        for r in range(1, len(priority)):
            lo, hi, _ = survey.excursion(layers, 0, r, True)
            assert float(lo) <= 1 / r <= float(hi) and float(hi - lo) < 1e-12
            rows.append(
                {
                    "r": r,
                    "contact": homes[r : r + 2],
                    "modes": {k: prediction(r, c) for k, c in MODES.items()},
                }
            )
        data["paths"][key] = {"sender": homes[0:2], "receivers": rows}
    return data


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
