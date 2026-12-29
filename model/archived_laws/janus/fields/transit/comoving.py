"""Bounds on the first possible signal to a farthest partner, with free local times."""
from fractions import Fraction as F
import json
from pathlib import Path

from . import incidence, ranges, simultaneous


def crossing(lo, hi):
    """First m with m*theta >= pi. Bound sin(m*theta)/sin(theta) recursively."""
    assert F(1, 2) < lo <= hi < 1  # 0 < theta < pi/3
    a = b = F(0)
    c = d = F(1)
    for m in range(2, 20):
        e, f = 2*lo*c-b, 2*hi*d-a
        if f < 0:
            return m
        if e <= 0:
            raise ArithmeticError("Unresolved turn")
        a, b, c, d = c, d, e, f
    raise ArithmeticError("Missing turn")


def bounds(chart):
    """Exact ceiling tests for flat, round and hyperbolic signal deadlines."""
    _, low, high = ranges.verify(chart)
    logs, _ = incidence.antipodes(chart)
    length = len(logs[0])-1
    radius, upper = F(length, 2)/high, F(length, 2)/low
    flat = int(2*radius)+1
    assert flat-1 < 2*radius <= 2*upper < flat
    sphere = crossing(1-1/(2*radius**2), 1-1/(2*upper**2))
    n = len(chart)
    rho = F({20: 1493, 80: 1879}[n], 2000)
    assert simultaneous.spectral(chart, rho)
    negative = next(m for m in range(1, length+1) if m*m*(1-rho) >= 4)
    if n == 20:
        # Dot products for the unit triples on each nontrivial shell.
        # T_2 = 1/9, T_3 = -7 sqrt(5)/27, T_4 = -79/81.
        # T_k denotes cos(k theta). The checks concern the preceding cut.
        e, _, _ = incidence.contacts(chart)
        u, v, _ = incidence.directions(e)
        p, w = e @ u @ e.T, e @ v @ e.T
        for i, log in enumerate(logs):
            for shell, expected in zip(log, ((3, 6), (2, 5), (1, 2),
                                             (-1, -2), (-2, -5), (-3, -6)), strict=True):
                assert {(p[i, j], w[i, j]) for j in shell} == {expected}
        q, Q = ranges.roots(F(5), F(5))
        assert F(1, 3) < q/3 and -F(1, 3) < F(1, 9)
        assert -q/3 < -7*Q/27 and -1 < -F(79, 81)
    return dict(homes=n, recorded=length, flat=flat, round=sphere,
                hyperbolic_upper=negative)


if __name__ == "__main__":
    for row in Path(__file__).with_name("results.jsonl").read_text().splitlines():
        print(bounds(json.loads(row)["chart"]))
