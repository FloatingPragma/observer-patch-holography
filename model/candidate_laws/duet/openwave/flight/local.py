"""Analytic bounds for home 4's first question and first ready tick after the meeting."""

from fractions import Fraction
from functools import cache
import json
from math import ceil, floor, isqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import funded

SCALE = 10**15
ROOT = isqrt(5 * SCALE**2)
GAMMA = [(3 + Fraction(ROOT + i, SCALE)) / 2 for i in (0, 1)]


@cache
def approval(n, score, extra, size=5):
    """Enclose exp((n gamma + score - 3 size - extra/2)/16) by alternating sums."""
    ends = []
    for i, gamma in enumerate(GAMMA):
        x = (3 * size + Fraction(extra, 2) - n * gamma - score) / 16
        assert 0 < x < 1
        term = total = Fraction(1)
        for k in range(1, 14 + i):
            term *= -x / k
            total += term
        ends.append(total)
    return ends


def weights(spare):
    """Check the active faces and count the available offers before redistribution."""
    sim, _ = funded.prepared(funded.HANDS["oblique"], "00", spare)
    row, _ = sim.compare(event(sim, (2, 3), funded.BIT), Branch([0, 0, 2, 2, 4, 4]))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    assert np.array_equal(sim.reserve2, funded.prices(spare))
    assert np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2).tolist() == [0, 7]
    assert 4 in sim.face_homes[0] and 4 not in sim.face_homes[7]
    a, b = [sum(int(sim.reserve2[h]) - 6 for h in sim.face_homes[j]) for j in (0, 7)]
    assert (a, b) == (2 + (spare == 4), 2 + (spare == 8))
    mark = away = rival = own = 0
    for op, w in funded.SLOTS.items():
        homes = sim.actors(op)
        if 4 in homes:
            mark += w
            if op.kind == "face" and op.index == 0 and homes[op.choice] == 4:
                own += w
        elif op.kind == "face" and op.index == 7:
            rival += w
        elif op.kind == "reserve" and sim.reserve2[homes[op.choice]] > 6:
            away += w
    assert (mark, own, rival, away) == (165, 5, 25, 10 + 6 * (spare == 8))
    return a, b, away


def enclose(a, b, away, tick, upper):
    """Split at the first transfer outside 4's list, bounding its chance by q."""
    c = a - 2  # Extra at 4. The other b halves can circulate.
    H = [165 * p for p in approval(1, 0, c, 1)] if tick else [165, 165]
    n = 5 if upper else 4
    q = away / (away + H[0] + 25 * approval(n, 0, b)[0])
    ends = []
    for i in (0, 1):
        score = 0 if upper else i

        def hit(x, y):
            return (
                5
                * approval(n, score, x)[i]
                / (H[1 - i] + 25 * approval(n, score, y)[1 - i])
            )

        initial = hit(a, b)
        later = hit(c, b) if i else hit(c + b, 0)
        p = (1 - q) * initial + q * later
        ends.append((ceil(p * 10**11) + 1 if i else floor(p * 10**11) - 1) / 10**11)
    return ends


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert law.BETA == 1 / 16 and law.MINIMUM2 == 6
    assert law.GAMMA == (3 + 5**0.5) / 2
    assert law.HAND_ENERGIES == ((0, 0), (1, 0), (1, 0), (0, 1), (0, 1))
    result = dict(bounds={}, ticks={})
    for spare in funded.SPARES:
        setup = weights(spare)
        for key in result:
            lower, upper = (enclose(*setup, key == "ticks", u) for u in (False, True))
            assert 0 < lower[0] < lower[1] < upper[0] < upper[1] < 1
            assert upper[0] - lower[1] > 0.00176
            result[key][str(spare)] = dict(upper=upper, lower=lower)
    return result


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
