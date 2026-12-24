"""An address-free phase reading from three received words per delivery."""

from math import gcd, lcm
from itertools import combinations
from flint import fmpq as Q
import numpy as np


def templates(first, second, length):
    """Fit the two sign triples only. Predict the rest from the constant band."""
    b = first / 2
    d = (second - 2) * Q(5, 4)
    if any(abs(x) != 1 for x in (*b, *d)) or abs(sum(b)) != 1 or sum(d) != -1:
        raise ValueError("Not a calibrated home")
    waves = [
        first,
        second,
        2 * (Q(21, 25) * b + Q(2, 5) * sum(b)),
        2 * (Q(21, 25) + Q(92, 125) * d),
    ]
    for _ in range(4, length):
        waves.append(Q(46, 25) * waves[-2] - waves[-4])
    return np.stack(waves[:length])


def ray(x):
    """An integer representative of an unoriented line."""
    scale = lcm(*(int(v.denominator) for v in x))
    u = tuple(int(v * scale) for v in x)
    norm = gcd(*u)
    if not norm:
        raise ValueError("Zero reading")
    sign = 1 if next(k for k in u if k) > 0 else -1
    return tuple(sign * v // norm for v in u)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def margin(lines):
    return min(
        1 - Q(dot(a, b) ** 2, dot(a, a) * dot(b, b)) for a, b in combinations(lines, 2)
    )


def read(panel):
    """The first two reports calibrate. Later reports are read one by one."""
    predicted = templates(*panel[:2], len(panel))
    if not np.array_equal(panel, predicted):
        raise ValueError("Phase forecast missed")
    index = {}
    for i, words in enumerate(predicted):
        index.setdefault(ray(words), []).append(i)
    order = list(range(2, len(panel)))[::-1]
    matches = [index[ray(Q(i + 2, 2 * i + 1) * panel[i])] for i in order]
    if any(i not in choices for i, choices in zip(order, matches, strict=True)):
        raise ValueError("Missing position")
    return sum(len(choices) == 1 for choices in matches), (
        margin(index) if len(index) == len(panel) else Q(0)
    )
