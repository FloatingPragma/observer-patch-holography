"""Test local optical-area conversions without fitting any of them to entropy."""

from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import sympy as sp

RIM = Path(__file__).resolve().parents[1]
Q = sp.Rational
PITCH = 10**6
B = sp.Matrix([[1, 0], [0, 1], [-1, -1]])
BOUNDS = {
    "open_pilot": Q(179, 1000),
    "open_sheet": Q(379, 1000),
    "sheet": Q(456, 10000),
}


def signal(counts, owners, scale=1):
    # Three signed seams telescope to a response with denominator at most 9N.
    bound = 9 * owners
    total = sum(counts)
    x = Fraction(total, 10**8).limit_denominator(bound)
    assert len(counts) == 3 and 4 * bound**2 < 10**8
    assert abs(x * 10**8 - total) < 2
    return Q(x) / scale


def optical_square(panel, face, owners):
    (row,) = [r for r in panel["cells"] if r["face"] == face]
    sums = zip(*row["oriented_counts"], strict=True)
    x, y, xx, yy, both, test = [
        signal(a, owners, scale) for a, scale in zip(sums, row["scales"], strict=True)
    ]
    assert x == y == 0 and test == 4 * xx + 9 * yy - 6 * (both - xx - yy)
    determinant = (4 * xx * yy - (both - xx - yy) ** 2) / 16
    assert xx > 0 and determinant > 0
    positions = {
        int(k): sp.Matrix(list(map(Q, v))) for k, v in panel["coordinates"].items()
    }
    z = positions[face]
    fan = (
        sum(
            sp.Matrix.hstack(positions[i] - z, positions[j] - z).det()
            for i, j in row["spokes"]
        )
        / 6
    )
    assert fan > 0 and fan == Q(row["chart_area"])
    return fan**2 / determinant


def observations(star, survey):
    assert star["home"] == survey["center"] and star["order"] == survey["priority"]
    n = survey["owners"]
    opened, *masked = survey["panels"]
    assert opened["closed"] is None and len(masked) == len(star["rows"]) == 3
    pilot = [optical_square(opened, face, n) for face in opened["opposite_faces"]]
    a, m = sp.zeros(3), sp.zeros(3)
    for i, panel in enumerate(masked):
        assert panel["closed"] == star["order"][i]
        for j, row in enumerate(star["rows"]):
            arm = row["arms"][i]
            assert (
                row["order"][0] == star["order"][j] and arm["closed"] == panel["closed"]
            )
            pulse = arm["pulse"]
            assert pulse["sides"] == 1
            (counts,) = zip(*pulse["counters"], strict=True)
            m[j, i] = abs(star["pilot"]["units"]) / (18 * signal(counts, n))
            assert m[j, i] in (1, 2) and 7 ** m[j, i] == arm["words"]
            a[j, i] = optical_square(panel, panel["opposite_faces"][j], n)
            assert a[j, i] == Q(arm["optical_square"])
    return pilot, a, m


def conversions(pilot, a, m, a0):
    """Squares of candidate areas in units of the undisturbed regular pilot.

    a is the matrix of squared optical areas. m comes from one-link impulses.
    """
    return {
        "open_pilot": a * sp.diag(*(1 / p for p in pilot)),
        "open_sheet": a * sp.diag(*(a0 / p**2 for p in pilot)),
        "sheet": sp.Matrix(3, 3, lambda j, i: a0 * m[j, i] ** 4 / a[j, i]),
    }


def excludes(squares, lower):
    """Both principal minors strictly positive on the zero-sum plane."""

    def down(q):
        k = isqrt(int(q * PITCH**2))
        assert k**2 <= q * PITCH**2 < (k + 1) ** 2
        return Q(k, PITCH)

    t = sp.Symbol("t")
    approx = sp.eye(3) + t * squares.applyfunc(down)
    p = B.T * (approx.T * approx - (lower + 3 * t / PITCH) ** 2 * sp.eye(3)) * B
    for expr in (p[0, 0], p.det()):
        f = sp.Poly(expr, t, domain=sp.QQ)
        if f.eval(0) <= 0 or f.count_roots() != 0:
            return False
    return True


def read():
    rotations = json.loads((RIM / "readings.json").read_bytes())
    raw = (RIM.parent / "optical_horizon/readings.json").read_bytes()
    assert sha256(raw).hexdigest() == rotations["previous_sha256"]
    survey = json.loads(raw)
    assert rotations["release"] == survey["release"] == "20261203-electric-seams-v1"
    assert rotations["manifests"] == survey["manifests"]
    assert survey["divisions_per_charge_third"] == 10**8
    return {
        s["home"]: observations(s, v)
        for s, v in zip(rotations["stars"], survey["surveys"], strict=True)
    }


def verify():
    if not __debug__:
        raise RuntimeError("The certificate requires assertions.")
    obs = read()
    (a0,) = set(obs[59][0])
    assert a0 == 27
    pilot, a, m = obs[22]
    assert (sp.eye(3) + m) * B == sp.zeros(3, 2)
    assert all(a[(i + 1) % 3, i] != 4 * a[i, i] for i in range(3))
    for name, squares in conversions(pilot, a, m, a0).items():
        assert excludes(squares, BOUNDS[name])
        print(name, "relative residual >", BOUNDS[name])
    print("Open 22 pilot areas", [float(sp.sqrt(p)) for p in pilot])
    print(
        "Conditional sheet lapse",
        (a0 * m.multiply_elementwise(m))
        .multiply_elementwise(a.applyfunc(lambda q: 1 / q))
        .applyfunc(sp.sqrt)
        .evalf(8),
    )


if __name__ == "__main__":
    verify()
