"""Exact two-date controls in exponential coordinates, with b = ln(2)."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def control(p, q, r, direct_step):
    # Nominal half period 4, h_23 = 1. Lengths p,q,r in [1,3].
    # q = 0 is the boundary control. The intervening wait is 4-q.
    T = 2 * (p + q)
    H = 2 ** (3 - p)
    X = (2**24, 2 ** (24 + 4 * 8))
    worker = []
    direct = []
    for x in X:
        # Undo the nominal translation, then compose the two nonzero
        # advances and the proper waits in chronological order.
        start = Q(x, 2 ** (T + 4 - q + 3 - p))
        w = ((start + 2 * q) * 2 ** (4 - q) + 2 * p) * H
        d = (Q(x, 2 ** (direct_step + 3 - r)) + direct_step) * 2 ** (3 - r)
        worker.append(w)
        direct.append(d)
    G = T * H * (1 - Q(1, 2**q))
    # ln 2 > 1/2 gives a rational upper bound for C.
    C = 2 ** (4 + 2 * 8 + 1)
    lower = G * (X[1] - X[0]) / ((X[1] + C) * worker[0] + (X[0] + C) * worker[1])
    need = max(max(w / d, d / w) - 1 for w, d in zip(worker, direct, strict=True))
    assert need >= lower
    if q:
        assert lower > 0
    else:
        assert r == p and direct_step == 2 * p and need == lower == 0


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    count = 0
    for p, q, r in product(range(1, 4), repeat=3):
        for step in range(2 * r + 1):
            control(p, q, r, step)
            count += 1
    for p in range(1, 4):
        control(p, 0, p, 2 * p)
    assert count == 135
    print(count, "positive length controls and three zero-length controls")


if __name__ == "__main__":
    check()
    run_path(str(HERE.parents[2] / "openRSI/clock/returns/unequal.py"))["records"]()
