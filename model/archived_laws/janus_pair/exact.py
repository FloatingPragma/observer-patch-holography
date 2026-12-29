"""Exact arithmetic for the two finite detector checks."""

from ..janus import law as janus, network


def add(*terms):
    return tuple(map(sum, zip(*terms, strict=True)))


def mul(a, b):
    x, y = a
    z, t = b
    return x * z + 5 * y * t, x * t + y * z


def dot5(a, b):
    sign = network.side(a, b)
    return (5 * sign, 0) if janus.aligned(a, b) else (0, sign)
