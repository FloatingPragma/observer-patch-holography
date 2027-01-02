"""Exact transports for SWITCHES.md and a polynomial identity check."""

from fractions import Fraction as Q
from gzip import decompress
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("compressed.py")))
BITS = (0, 1)


def patterns():
    """Record digits are 0 for failure, 1 or 2 for success with bit 0 or 1."""
    # I. Directed cycle on pairs and three arbitrary constants.
    for triple in product(BITS, repeat=3):
        m = dict.fromkeys(C["RECORDS"], C["ZERO"])
        for z in m:
            a, b, c = z
            if a and b and c:
                m[z] = triple
            elif a and b:
                m[z] = (b - 1, 1, 0)
            elif a and c:
                m[z] = (1, 0, a - 1)
            elif b and c:
                m[z] = (0, c - 1, 1)
        yield m

    # II. B has demand one on AB and ABC.
    for f, d in product(product(BITS, repeat=4), BITS):
        m = dict.fromkeys(C["RECORDS"], C["ZERO"])
        for z in m:
            a, b, c = z
            if a and b and c:
                m[z] = (f[2 * (b - 1) + c - 1], 1, d)
            elif a and b:
                m[z] = (1, 1, 0)
            elif a and c:
                m[z] = (1, 0, a - 1)
            elif b and c:
                m[z] = (0, c - 1, 1)
        yield m

    # III. B has demand zero on AB and ABC, with a switch of sign order.
    for x, y, d, v in product(BITS, repeat=4):
        m = dict.fromkeys(C["RECORDS"], C["ZERO"])
        for z in m:
            a, b, c = z
            if a and b and c:
                m[z] = ((c - 1) ^ v, 0, y) if b == 1 else (x, 0, a - 1)
            elif a and b:
                m[z] = (1, 0, 0)
            elif a and c:
                m[z] = (1, 0, d)
            elif b and c:
                m[z] = (0, c - 1, 1)
        yield m


def gap(t):
    return 24 * t**3 + 104 * t**2 + 24 * t - 1


def mixture(t):
    b3 = 100 * t**2
    g = 5 * t * (1 - 7 * t - t * t)
    return Q(1, 4) - b3, b3, g, Q(3, 4) - g


def rate():
    lo, hi = Q(4819984760, 10**10), Q(4819984761, 10**10)
    left, right = 1 - 2 * hi, 1 - 2 * lo
    assert gap(left) < 0 < gap(right)
    assert 0 < left < right < Q(1, 20)
    # The G1 weight increases throughout this interval.
    assert 1 - 14 * right - 3 * right**2 > 0
    for t in (left, right):
        b1, b3, g, h = mixture(t)
        assert min(b1, b3) > 0 and b1 + b3 == Q(1, 4)
        assert Q(1, 2) < h < Q(5, 8) and h + g == Q(3, 4)

    flags = [(4, 3, 3, 2), (202, 159, 138, 107), (6, 6, 4, 4), (1, 1, 1, 1)]
    den = [a + 3 * b + 3 * c + d for a, b, c, d in flags]
    # Differences are cubics. Four-point interpolation checks the identities.
    for t in map(Q, range(4)):
        p = (1 - t) / 2
        x, y, z = [
            sum(u * Q(8 * law[i], d) for u, law, d in zip(mixture(t), flags, den))
            for i in (1, 2, 3)
        ]
        assert x == 8 * p * (1 - p) ** 2 and y == 8 * p**2 * (1 - p)
        assert z - 8 * p**3 == gap(t) / 12
    print("0.4819984760 < P < 0.4819984761")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    data = loads(decompress(Path(__file__).with_name("switches.json.gz").read_bytes()))
    assert len(data) == 56
    for m, row in zip(patterns(), data, strict=True):
        C["check"](row, m, 1, 2, False)
    print("Verified 8 + 32 + 16 half-success transports including all failures.")
    rate()


if __name__ == "__main__":
    main()
