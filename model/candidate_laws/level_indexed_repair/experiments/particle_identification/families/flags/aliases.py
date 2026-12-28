"""Identify the first phase wrapping compatible with the quoted mass intervals."""

from fractions import Fraction as F
from itertools import permutations
from math import ceil, floor

masses = [F(x) for x in ("0.51099895000", "105.6583755", "1776.93")]
errors = [F(x) for x in ("0.00000000015", "0.0000023", "0.09")]


def alias():
    e, m, t = masses
    de, dm, dt = errors
    low = (t - dt - m - dm) / (m + dm - e + de)
    high = (t + dt - m + dm) / (m - dm - e - de)
    allowed = {((b - a) % 5, (c - b) % 5) for a, b, c in permutations((0, 2, 3))}
    best = None
    # p and q are successive positive energy gaps in units of a fifth-turn.
    p = 1
    while best is None or p + ceil(low * p) <= best[0]:
        for q in range(ceil(low * p), floor(high * p) + 1):
            if (p % 5, q % 5) in allowed and (best is None or p + q < best[0]):
                best = (p + q, p, q)
        p += 1
    assert best == (642, 38, 604)
    predicted = m + (m - e) * F(604, 38)
    assert abs(predicted - t) <= dt
    return dict(
        ratioInterval=[float(low), float(high)],
        span=best[0],
        gaps=list(best[1:]),
        tauWithCentralCalibration=float(predicted),
    )


if __name__ == "__main__":
    print(alias())
