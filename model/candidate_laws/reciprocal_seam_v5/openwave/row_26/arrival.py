"""A local arrival, a transfer probe and a clock at calibrated World contacts."""

import json
from fractions import Fraction
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ... import dynamics as v5
from ...research.holography.common.settled.skytime import clock
from ...research.holography.common.settled.walk import survey

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171253
TRIALS = 2**19
LIMIT = 1536
EDGE = ((0, 1),)


def pair(labels, visits, other=0):
    """A second entrance order with amplitude ratio other, on the same blank link."""
    initial = v5.launch(labels, [0])
    if other:
        reverse = v5.launch(labels[::-1], [0])
        initial.update({key: other * amp for key, amp in reverse.items()})
        initial = {k: u / sqrt(1 + abs(other) ** 2) for k, u in initial.items()}
    result = v5.distribution(v5.release(initial, EDGE, visits))
    return sum(p for ((_, right), _), p in result.items() if right == 4)


def launch():
    """Sharp, relative quarter turns, even and odd signed controls."""
    controls = {}
    for name, z in (
        ("sharp", 0),
        ("plus", 1j),
        ("minus", -1j),
        ("even", 1),
        ("odd", -1),
    ):
        prob = pair((4, 0), 1, z)
        sign = 2 * z.real / (1 + abs(z) ** 2)
        controls[name] = {"leaves": round(prob, 14), "exchange": (1 - sign) * pi / 4}
    return controls


def maxima(rng, end, alpha):
    """Every intermediate detector writes, including the first outward visit.
    Stop at a return to the source or a first arrival at end."""
    x = (rng.random(TRIALS) < alpha).astype(int)
    peak = x.copy()
    steps = x.copy()
    while True:
        live = (x > 0) & (x < end)
        indices = np.flatnonzero(live)
        if not len(indices):
            break
        x[indices] += 2 * rng.integers(0, 2, size=len(indices)) - 1
        steps[indices] += 1
        peak[indices] = np.maximum(peak[indices], x[indices])
    return {
        "furthest": np.bincount(peak, minlength=end + 1).tolist(),
        "steps_given_far_sum": int(steps[x == end].sum()),
    }


def receiver(rng, hit, stay, empty, n=TRIALS):
    """One trial per clock input pair. No arrival bit enters the counter."""
    reached = rng.random(n) < hit
    after = rng.random(n) < np.where(reached, stay[1], stay[0])
    z = np.column_stack((np.ones(n, bool), after))
    fair = rng.random(z.shape) < stay[0]
    ticks, disagree, simple = clock.ticks(z, fair)
    repeats = rng.random(n) < hit
    again = rng.random(n) < np.where(repeats, stay[1], stay[0])
    independent = clock.ticks(np.column_stack((again, after)), fair)[0]
    check = rng.random(n) < hit
    through = rng.random(n) < np.where(check, empty[1], empty[0])
    return {
        "arrivals": int(reached.sum()),
        "changes": disagree,
        "ticks": ticks,
        "two_visit_empty": int(through.sum()),
        "separate_ticks": independent,
        "no_memory": simple,
    }


def row(layers, d, rng, alpha, stay, empty):
    """Use the propagated hit probability, with all unresolved tails counted as misses."""
    lo, hi, n = survey.excursion(layers, 0, d, True, limit=LIMIT)
    u, v, m = survey.excursion(layers, 0, d, False, limit=LIMIT)
    assert lo <= Fraction(1, d) <= hi and hi - lo < Fraction(1, 10**12)
    assert v - u < Fraction(1, 10**12)
    a = receiver(rng, float(lo) * alpha, stay, empty)
    b = receiver(rng, float(u) * alpha, stay, empty)
    return {
        "range": d,
        "marked_writes": n,
        "free_writes": m,
        "marked_hit_given_departure": float(lo),
        "free_hit_given_departure": float(u),
        "marked": a,
        "free": b,
    }


def run():
    rng = np.random.default_rng(SEED)
    launches = launch()
    alpha = launches["sharp"]["leaves"]
    stay = [pair((j, 4), 1) for j in (0, 4)]
    empty = [1 - pair((j, 4), 2) for j in (0, 4)]
    np.testing.assert_allclose([stay, empty], [[0.5, 1], [1, 0]], rtol=0, atol=1e-14)
    record = {
        "source": survey.stream.PIN,
        "extension": survey.PIN,
        "seed": SEED,
        "attempts": TRIALS,
        "deadline": LIMIT,
        "launches": launches,
        "calibration": int(rng.binomial(TRIALS, alpha)),
        "blank": receiver(rng, 0, stay, empty),
    }
    for key, (names, ranks) in survey.sources().items():
        layers = survey.register(names, ranks)
        end = len(ranks) - 1
        record[key] = {
            "homes": names,
            "priority": ranks,
            "layers": layers,
            "survey": maxima(rng, end, alpha),
            "stations": [
                row(layers, d, rng, alpha, stay, empty) for d in range(1, end + 1)
            ],
        }
    return record


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
