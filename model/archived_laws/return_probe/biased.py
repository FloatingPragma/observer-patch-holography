"""An intercept on one pentagon. Three weighted real filters, no preparation table."""

from random import Random

from flint import arb

from ..return_vote.law import dot, unit_axes
from .hardware import Probe, agree


def normalized(vector):
    length = dot(vector, vector).sqrt()
    return tuple(value / length for value in vector)


def vector(command):
    port, polarity = command
    return normalized(tuple(polarity * value for value in unit_axes()[port]))


def axes(swap):
    z = vector((0, 1))
    primary = vector((1, 1))
    t = dot(primary, z)
    x = normalized(tuple(v - t * w for v, w in zip(primary, z, strict=True)))
    y = tuple(z[i - 2] * x[i - 1] - z[i - 1] * x[i - 2] for i in range(3))
    if swap:
        x, y = y, tuple(-v for v in x)
    return x, y, z


def frame(swap, index):
    x, y, z = axes(swap)
    if index == 0:
        return x, y, z, arb(3) / 5, arb(4) / 5
    if index == 1:
        return y, x, tuple(-v for v in z), arb(3) / 5, arb(4) / 5
    return x, z, tuple(-v for v in y), arb(0), arb(1)


def affine(first, beam, row):
    x, y, z, d, c = row
    s, t, r = c * dot(x, beam), -c * dot(y, beam), dot(z, beam)
    driven = tuple(s * i + t * j + r * k for i, j, k in zip(x, y, z, strict=True))
    return first(driven) + d * r


def channel(random, u, v, swap):
    """First and second are normalized projection filters, never labels."""
    while True:
        index = random.randrange(3)
        if index != 2 and random.randrange(5) < 3:
            if not agree(random, u, lambda beam: dot(frame(swap, index)[2], beam)):
                continue
        elif not random.getrandbits(1):
            continue
        if agree(random, v, lambda beam: affine(u, beam, frame(swap, index))):
            return index


class Biased(Probe):
    def measure(self, corner, left, right):
        stream = Random(f"bias/{self.seed}/{corner}")

        def first(r):
            return dot(vector(left), r)

        def last(r):
            return dot(vector(right), r)

        answer = channel(stream, first, last, swap=not self.rotate)
        return [(0, 1), (0, -1), (1, 1)][answer]
