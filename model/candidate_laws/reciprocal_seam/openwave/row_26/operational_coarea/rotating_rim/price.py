"""Uniform lower bound on the three normalized entropy residuals at observer 22."""

from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
PITCH = 10**5
LOW = sp.Rational(956, 10000)
HIGH = sp.Rational(957, 10000)
B = sp.Matrix([[1, 0], [0, 1], [-1, -1]])


def recorded_squares(home):
    records = json.loads((HERE / "readings.json").read_bytes())
    previous = (HERE.parent / "optical_horizon/readings.json").read_bytes()
    assert sha256(previous).hexdigest() == records["previous_sha256"]
    assert records["release"] == "20261203-electric-seams-v1"
    assert records["manifests"] == json.loads(previous)["manifests"]
    (star,) = [s for s in records["stars"] if s["home"] == home]
    order = star["order"]
    if home == 22:
        assert order == [9, 23, 28]
    assert len(set(order)) == len(order) == len(star["rows"]) == 3
    squares = sp.zeros(3)
    for j, row in enumerate(star["rows"]):
        assert row["order"] == order[j:] + order[:j]
        for i, (address, arm) in enumerate(zip(order, row["arms"], strict=True)):
            assert arm["closed"] == address and arm["words"] == 7 ** (1 + (i != j))
            assert arm["optical_square"] == star["squares"][i][int(i != j)]
            squares[j, i] = sp.Rational(arm["optical_square"])
    return squares


def lower_area(square):
    assert square > 0
    n = isqrt(int(square * PITCH**2))
    assert n**2 <= square * PITCH**2 < (n + 1) ** 2
    return sp.Rational(n, PITCH)


def positive_minors(area):
    """Absorb all nine root errors before isolating real roots."""
    t = sp.Symbol("t")
    m = sp.eye(3) + t * area
    target = LOW + 3 * t / PITCH
    p = B.T * (m.T * m - target**2 * sp.eye(3)) * B
    for f in (p[0, 0], p.det()):
        poly = sp.Poly(f, t, domain=sp.QQ)
        if poly.eval(0) <= 0 or poly.count_roots() != 0:
            return False
    return True


def verify():
    if not __debug__:
        raise RuntimeError("The rational certificate requires assertions.")
    squares = recorded_squares(22)
    assert all(squares[(i + 1) % 3, i] > squares[i, i] for i in range(3))
    area = squares.applyfunc(lower_area)
    assert positive_minors(area)
    # A supplied common volume and comparison, only for the upper bound.
    d = sp.Matrix([7, -25, 18])
    v = sp.Matrix([1, 19, 26])
    t = sp.Rational(5, 16)
    assert sum(d) == v.dot(d) == 0
    r = d + t * area * d
    room = HIGH - 3 * t / PITCH
    assert room > 0 and r.dot(r) < room**2 * d.dot(d)


if __name__ == "__main__":
    verify()
    print("Observer 22 minimum relative residual between 9.56% and 9.57%.")
