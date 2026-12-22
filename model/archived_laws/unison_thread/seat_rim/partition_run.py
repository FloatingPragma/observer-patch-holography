"""Stratify on input intervals, retaining all offers and running full Thread."""

from functools import partial
from itertools import product
from math import sqrt
from pathlib import Path
import sys

from scipy.special import ndtr, ndtri

from . import run as r

VIEW = r.HERE / "partition_view"
BOOK = {
    f"{i:03}": x
    for i, x in enumerate(
        product(range(2), (-1, 1), range(3), range(3), range(3), range(2), range(3))
    )
}


def pin():
    return dict(**r.pin(), partition=r.s.digest(r.HERE / "PARTITION_PLAN.md"))


def bounds(m):
    q0, k0 = r.setting(m, 0)
    q1, k1 = r.setting(m, 1)
    return (0.0, 1 - q1, 1 - q0, 1.0), (0.0, ndtr(-k0), ndtr(-k1), 1.0)


def interval(z, j, edges, slot, polarity):
    a, b = z[:, j]
    lower, upper = edges[slot : slot + 2]
    u = ndtr(polarity * (a - b) / sqrt(2))
    t = lower + (upper - lower) * u
    if not lower < t < upper:
        raise ValueError("input on boundary")
    contrast = polarity * ndtri(t) / sqrt(2)
    mean = (a + b) / 2
    z[:, j] = mean + contrast, mean - contrast


def condition(z, config, t):
    m, h, g, u, v, f, arm = config
    gate, band = bounds(m)
    if t == 5:
        interval(z, 0, gate, g, 1)
        interval(z, 7, band, u, h)
        interval(z, 2, band, v, h)
        r.direct(z, (m, arm, 0, h, 0))
    elif t == 6:
        interval(z, r.EDGES[0], (0.0, 0.5, 1.0), f, 1)
    else:
        raise ValueError("wrong label")


if __name__ == "__main__":
    folder = Path(sys.argv[2])
    r.s.repeat.generate(
        Path(sys.argv[1]), folder, BOOK, pin(), task=partial(r.one, condition=condition)
    )
    r.old.packet.pack(folder, Path(sys.argv[3]), BOOK)
