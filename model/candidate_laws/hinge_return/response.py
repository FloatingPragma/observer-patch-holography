"""Identify the response to a change of input using only the two local books."""

from fractions import Fraction as Q
import json

import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from .read import back, sign
from .replay import SEED, digest, execute, independent, toggle


def paired(s, h, base, probe):
    """Align the receiver's three incoming lanes with its neighbours' reports."""
    if len(base) != len(probe) or len(base) < 3:
        raise ValueError("Mismatched or missing appointments")

    def orient(book):
        signs = tuple(map(sign, back(book[0], s, h)))
        return [
            tuple(x * y for x, y in zip(signs, back(row, s, h), strict=True))
            for row in book[1:]
        ]

    streams = []
    for t, (x, y) in enumerate(zip(orient(base), orient(probe), strict=True)):
        incoming = base[t, h] - probe[t, h]
        out = tuple(a - b for a, b in zip(x, y, strict=True))
        if len(set(incoming + np.asarray(out, dtype=object))) != 1:
            raise ValueError("Differential component is not an immediate reversal")
        u, v = sum(incoming) / 3, sum(out) / 3
        streams.append(
            ((u, v), *((x - u, y - v) for x, y in zip(incoming, out, strict=True)))
        )
    return [list(zip(*pairs, strict=True)) for pairs in zip(*streams, strict=True)]


def response(incident, returned):
    """Solve the causal convolution by its first nonzero change."""
    if not incident or len(incident) != len(returned) or not incident[0]:
        raise ValueError("Need equal series with a nonzero first change")
    taps = []
    for t, y in enumerate(returned):
        previous = sum(c * incident[t - j] for j, c in enumerate(taps))
        taps.append((y - previous) / incident[0])
    return taps


def delays(a):
    """Group delay of the measured one-memory transfer at z=+1 and z=-1."""
    if a == 1:
        return Q(0), Q(0)
    if not 0 <= a < 1:
        raise ValueError("Outside this relay family")
    return (1 - a) / (1 + a), (1 + a) / (1 - a)


def compare(seed):
    s = Screen(0)
    start = execute(s, law.opening(s, seed))
    blank = -np.sign(start[0]).astype(np.int8)
    runs = {}
    for mask in range(4):
        op = toggle(
            s, blank, 0, [side for i, side in enumerate((0, 2)) if mask >> i & 1]
        )
        for loaded in (False, True):
            opening = toggle(s, op, 5, [0]) if loaded else op
            probe = toggle(s, opening, 5, range(3))
            base = execute(s, opening)
            alt = execute(s, probe)
            independent(s, opening, 0, None, base)
            independent(s, probe, 0, None, alt)
            mean, *differences = paired(s, 0, base, alt)
            taps = response(*mean)
            a = taps[0]
            assert taps[1:] == [(1 - a * a) * (-a) ** i for i in range(len(taps) - 1)]
            for incoming, returned in differences:
                assert response(incoming, returned) == [-1] + [0] * (len(incoming) - 1)
            low, high = delays(a)
            assert low == Q(mask.bit_count(), 3)
            assert (low == high) == (mask == 0)
            runs[f"{mask}-{int(loaded)}"] = dict(
                original=digest(base),
                probe=digest(alt),
                taps=list(map(str, taps)),
                constant=str(low),
                alternating=str(high),
            )
    return runs


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return {str(seed): compare(seed) for seed in (SEED, 14130154, 14130155)}


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
