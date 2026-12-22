"""Three named observers, independently supplied local pulse lengths and separate shots."""

import numpy as np

from ..sector import Law
from .panel import Panel
from .reader import angle, relay
from .sectors import responses


def settings(home, sending):
    # Three isolated forward pulses. A receiving bank uses different lengths.
    j = (home % 5) * 0.003
    return (0.0, 0.21 + j, 0.45 - j) if sending else (0.0, 0.25 - j, 0.48 + j)


def experiment(layout, block, law=Law(), **options):
    panel = Panel(layout, block, law, **options)
    a, b, c = (0, 16, 12) if layout.ring else (16, 0, 3)
    bookings = [
        (a, b, 0.34), (b, b, 0.0), (b, c, 0.43),
        (a, c, 0.77), (a, b, 0.51), (a, a, 0.17), (a, a, 0.0),
    ]
    if layout.ring:
        raw = responses(panel, bookings)
    else:
        raw = [None] * len(bookings)
    return [
        panel.count_table(x, y, t, settings(x, True), settings(y, False), response=m)
        for (x, y, t), m in zip(bookings, raw, strict=True)
    ]


def compare(tables, error=0.0):
    first, local, second, check, later, self_later, self_zero = tables
    template = relay(first, local, second, error)
    predicted, bound = template.predict(check[template.pivot], error)
    return {
        "anchor": template.pivot,
        "max_error": float(abs(check - predicted).max()),
        "prediction_bound": bound,
        "remote": angle(first, later, error),
        "home": angle(self_zero, self_later, error),
    }
