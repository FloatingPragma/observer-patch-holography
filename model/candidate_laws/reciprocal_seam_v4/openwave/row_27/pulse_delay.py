"""Passive timing comparisons between two adjacent receivers of the same pulse."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import material_ping as m

OUT = Path(__file__).with_suffix(".json")
SLOTS = (5, 6)


def profiles(phase, unread=False):
    """All-attempt probabilities divided by p, ages 1 through 6 after A."""
    s, x, y = m.guide()
    v = ((x == 8) + phase * (x == 9)) * np.isin(y, [2, 3])
    rows = [[], []]
    for t in range(1, 7):
        v = m.run(s, v, t, 1)
        # Dyadic amplitudes, at most two nontrivial swaps per layer.
        for j, row in zip(SLOTS, rows, strict=True):
            z = v[y == j].ravel()
            row.append(F(float(z.real @ z.real + z.imag @ z.imag)) / 2)
        if unread and t == 4:
            v = np.stack([v * (y == 5), v * (y != 5)], axis=1)
    return rows


def normalized(rows):
    return [
        [v / row[start] for v in row[start:]]
        for row, start in zip(rows, (1, 2), strict=True)
    ]


def delayed(rows):
    """On one quarter of trials, read the previous report at each appointed age."""
    return [
        [(3 * x + y) / 4 for x, y in zip(row, [F(0)] + row[:-1], strict=True)]
        for row in rows
    ]


def convolution(a, b, k):
    return sum(a[i] * b[k - i] for i in range(k + 1))


def compare(base, other):
    a, b = normalized(base)
    c, d = normalized(other)
    return dict(
        cross_lag_two=convolution(a, d, 2) - convolution(c, b, 2),
        near_forward=c[3] - a[3],
        near_reverse=(a[4] - c[4]) - (a[3] - c[3]) / 4,
        late_fraction=[row[4] / (row[3] + row[4]) for row in other],
    )


def report():
    p = m.edge_rate()
    a = profiles(1.0)
    b = profiles(1j)
    return dict(
        manifest_sha256=m.waves.step.PIN,
        sender=m.E[3],
        receivers=[m.E[j] for j in SLOTS],
        post_a_ages=list(range(1, 7)),
        edge_probability=p,
        probabilities_over_p=dict(plus=a, i=b),
        unread_age_five_over_p=[[r[4] for r in profiles(ph, True)] for ph in (1.0, 1j)],
        age_five_change=[float((y[4] - x[4]) * p) for x, y in zip(a, b, strict=True)],
        plus_late_fraction=compare(a, a)["late_fraction"],
        phase_change=compare(a, b),
        delay_control=compare(a, delayed(a)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
