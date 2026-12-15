"""A fresh two-write scattering experiment on the signed pulse."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import mark_echo, signed_marks as marks

OUT = Path(__file__).with_suffix(".json")


def packet(n, width):
    """A single occupied E,D pair at the central sweep. Use the full causal cone."""
    idx, g = marks.shape(width, n)
    centre = idx[len(g) // 2]
    size, tap = marks.guide.geometry(len(g) // 2 + 1)
    terms = np.zeros((size, len(g), 2), complex)
    mid = len(g) // 2
    terms[tap : tap + 4, mid] = marks.guide.PILOTS
    for direction in (1, -1):
        for j in range(1, mid + 1):
            k = mid + direction * j
            terms[:, k] = mark_echo.sweep(
                terms[:, k - direction], reverse=direction > 0
            )
    assert centre == 3 * n // 8
    return sqrt(pi) * (terms[:, :, 0] * g) @ terms[:, :, 1].T


def detector(x):
    """Columns are the possible positions on the probed path, rows the partner."""
    left, right = x[:, 1:-1:2], x[:, 2::2]
    # Distinct surviving 2 locations on a dark click, before irrelevant edge turns.
    clicks = (abs(left) ** 2 + abs(left - right) ** 2 + abs(right) ** 2).sum(
        axis=0
    ) / 16
    offsets = [float(clicks[shift::2].sum()) for shift in (0, 1)]
    return sum(offsets) / 2


def row(n, width):
    x = packet(n, width)
    b = float(np.vdot(x, x).real)
    dark = [detector(x.T), detector(x)]
    price = 2 * n * (16 * sum(dark) - b)
    _, probs = marks.trials(width, n)
    h2 = marks.read(n, probs["blank_chance"], probs["agree"])
    cost = pi * float(h2.sum()) / n
    return dict(
        width=width,
        sweeps=n,
        occupied_slope=b,
        dark_slopes=dark,
        contact=price,
        signs=cost,
        ratio=price / cost,
    )


def report():
    return dict(
        scope="Prepared signed pulse at the central sweep. Two-write all-attempt scattering.",
        runs=[row(n, b) for b in marks.p.WIDTHS for n in marks.GRIDS],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
