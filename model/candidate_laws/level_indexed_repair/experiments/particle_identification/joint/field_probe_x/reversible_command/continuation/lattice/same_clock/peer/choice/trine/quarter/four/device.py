"""Two controlled writing orders per pair. No probability or phase enters service."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "device.py"))
AXES = (0, 1, 2, 4, 7, "T")
BITS = (0, 1)


def lift(v, f, r, p, q):
    u = (f ^ r) | (r << 3)
    a = u ^ v ^ (15 * p)
    b = u ^ Q["rotate"](v) ^ (15 * q)
    return tuple(tuple((w >> i) & 1 for w in (u, a, b)) for i in range(4))


def enroll(axis, minus=False, reuse=False):
    for v, f in Q["enroll"](axis, minus):
        for r, p, q in product(BITS, repeat=3):
            if not reuse or q == p:
                yield lift(v, f, r, p, q)


def context(s):
    return Q["bits"](s) + (s.bit_count() % 2,)


def coverage():
    """All local instructions, both gates, both outlets, plus cross checks."""
    for j, gate, side in product(range(8), BITS, BITS):
        cfg = tuple(Q["bits"]((j + 3 * i) % 8) for i in range(4))
        yield cfg, (gate,) * 4, (side,) * 4
    for s, g in product(range(8), BITS):
        yield lift(s, 7 - s, g, s % 2, g ^ 1), context(7 - s), context(s ^ (g * 7))
    for s, g in product(range(8), BITS):
        yield lift(s, 7 - s, g, s % 2, g ^ 1), (g,) * 4, context(s)
