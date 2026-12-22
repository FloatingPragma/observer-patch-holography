"""Predict the first resolved contrast in each direction without field timing data."""

from math import ceil, log

import numpy as np

from ......reader import Band
from ....law import prices
from ....timing.reader import overlap, ratio
from ...settling.movement.preparation import check_domain
from ...settling.phase import counts
from ...settling.words import FULL
from ..apparatus import checked, envelopes
from ..motion import leakage
from ..reader import POWER
from .calibration import centre, emission, infer
from .evolution import evolve, launch, signs
from .operator import generator, layout


THRESHOLD = .38
ERROR = .008
POSITIONS = 8
NUMERICAL = 1e-6


def contrast(row):
    """Bound the largest absolute difference of the two measured signs."""
    x0, y0, x1, y1 = row
    deltas = (x1-x0, y1-y0)
    return Band(max(0., *(max(d.low, -d.high) for d in deltas)),
                max(max(map(abs, d)) for d in deltas))


def marker(series):
    """First resolved bin. Keep a tie distinct from no crossing on this grid."""
    if len(series) != POSITIONS or any(len(row) != 4 for row in series):
        raise ValueError("Need both signs on pulse and blank in every bin")
    for j, row in enumerate(series, 1):
        gap = contrast(row)
        if gap.low > THRESHOLD:
            return j
        if gap.high >= THRESHOLD:
            return "unresolved"
    return None


def decode(row, bit_error=.005):
    """Choose one axis without inspecting received signs or guessing a bit."""
    if len(row) != 4 or not 0 < bit_error < 1:
        raise ValueError("Invalid binary comparison")
    margin = contrast(row).low
    if margin <= 0:
        return None
    for axis in (0, 1):
        a, b = row[axis], row[axis+2]
        lo, hi = (a, b) if a.low < b.low else (b, a)
        if hi.low-lo.high >= margin:
            return {"axis": "XY"[axis], "positive_pulse": bool(a.low < b.low),
                    "threshold": (lo.high+hi.low)/2, "margin": margin,
                    "copies": ceil(8*log(1/bit_error)/margin**2)}
    raise ArithmeticError("No matching axis")


def series(h, end, stride, n, uncertainty=None):
    # Each bin is a fresh launch. Reuse earlier numerical products only.
    states = launch(end)
    out = []
    for j in range(1, POSITIONS+1):
        states = evolve(h, stride, states)
        ticks = j*stride
        width = 2*(NUMERICAL+leakage(n, ticks))
        width += 2*(ERROR if uncertainty is None else ticks*uncertainty)
        out.append([Band(max(-1., v-width), min(1., v+width))
                    for v in signs(states, end).ravel().tolist()])
    return out


def plan(patch, end, clock, n):
    """Select the local appointment, threshold and bit convention before release."""
    stride = round(.25/centre(clock.price[1]))
    if stride < 1 or stride*POSITIONS > 500:
        raise ValueError("Need a resolved local gate")
    early = series(clock.operator(patch), end, stride, n, clock.error(patch))
    return {"receiver": patch.book(end), "sender": patch.book(2-end),
            "stride": stride, "clock": clock, "predicted": early,
            "marker": marker(early), "bit": decode(early[-1])}


def verify(net, final, repair, *, shared=True, ticks=(.011, .0095), verbose=False):
    """Both local calibrations and predictions precede both source releases."""
    r = check_domain(net, final, repair)
    patch = layout(net, shared=shared)
    n = len(final)
    if len(ticks) != 2 or not all(0 < t <= .0125 for t in ticks):
        raise ValueError("Need two local ticks")
    rows = []
    phases = 0
    for end, tick in zip((0, 2), ticks, strict=True):
        records = emission(net, final, repair, patch, end, tick)
        phases += len(records)
        length = len(patch.rings[end])
        fit = infer(checked(records), length)
        clock = infer(envelopes(records), length)
        overlap(clock.magnetic, fit.magnetic)
        row = plan(patch, end, clock, n)
        if verbose:
            row["neutral"] = list(records.items())
        rows.append(row)
    x, y = (row["clock"] for row in rows)
    gear = overlap(ratio(x.hand, y.hand), ratio(x.price[1], y.price[1]),
                   ratio(x.magnetic, y.magnetic), ratio(y.interaction, x.interaction))
    # The law calculation below is hidden from the prediction.
    h = repair.coupling
    scale = 1+2*h*r*FULL
    physical = generator(patch, scale*prices(), scale, h/scale**2)
    for end, tick, row in zip((0, 2), ticks, rows, strict=True):
        actual = series(physical*tick, end, row["stride"], n)
        for predicted, observed in zip(row["predicted"], actual, strict=True):
            for a, b in zip(predicted, observed, strict=True):
                overlap(a, b)
        if row["marker"] != marker(actual):
            raise ArithmeticError("First crossing did not resolve as predicted")
        row["observed_marker"] = marker(actual)
        row["held_contrasts"] = list(map(contrast, actual))
        if verbose:
            row["observed"] = actual
        else:
            row["forecast_contrasts"] = list(map(contrast, row.pop("predicted")))
    means = 2*(POWER+1)*phases
    return {"shared_edges": shared, "patch": patch, "gear": gear, "directions": rows,
            "phase_means": means, "per_mean": counts(means, risk=.005),
            "per_sign": counts(8*POSITIONS, error=ERROR, risk=.005)}
