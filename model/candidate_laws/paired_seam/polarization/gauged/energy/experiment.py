"""Matched launches with a neutral pilot. Keep the charge-three price withheld."""

from ..law import prices
from ..timing.reader import overlap
from .balance import SIGNS, flux_step, ratios, weigh
from .law import Repair, generator
from .path import TICKS, trial, wiring


def sequence(measure):
    trials = []

    def joined(signs, sites=(0, 0, 0, 0)):
        records = []
        for s in (1, -1):
            data = measure([s*v for v in signs], sites, len(trials) % 3)
            trials.append(data)
            records.append(ratios(data["comparison"]))
        return tuple(records)

    pairs = [joined(pattern) for pattern in SIGNS]
    step = flux_step(*joined(SIGNS[0], (1, 0, 0, 0)))
    masses = weigh(pairs, step)
    f = prices()
    expected = step.scale(f[3]/f[1])
    check = flux_step(*joined(SIGNS[0], (0, 0, 0, 1)))
    overlap(expected, check)
    return {"readings": masses,
            "first_step": step, "third_step_prediction": expected, "third_step_check": check,
            "probe_from_first_preparation": trials[0]["comparison"]["mixing_from_far_edge"],
            "trials": trials}


def calculate(repair=Repair(), *, control=None):
    t = wiring()
    h = generator(t, repair, control=control)

    def measure(signs, sites, j):
        return trial(t, h, signs, sites, TICKS[j:]+TICKS[:j])

    return dict(sequence(measure), rule=repair, exchange_control=control)
