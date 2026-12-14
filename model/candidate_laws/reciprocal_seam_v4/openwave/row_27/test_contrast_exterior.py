from fractions import Fraction as F
from itertools import combinations, product
import json
from math import asin, sqrt

from scipy.integrate import quad

from . import contrast_exterior as c


def records(h, v):
    # Integrate in areal radius using the angle at the successive stations.
    def f(x):
        return 1 - h / x - v * x * x

    def inv(x):
        sine = sqrt(f(x) / f(1)) / (2 * x)
        return sine / (x * sqrt(f(x) * (1 - sine * sine)))

    Z = f(2) / f(1)
    phi = quad(inv, 1, 2, epsabs=1e-12)[0]
    return Z, phi, phi + asin(sqrt(Z) / 4) - asin(0.5)


def test_held_ray_and_clock_degeneracy():
    data = c.read()
    assert data == json.loads(c.OUT.read_text())
    a, b, rival = data["controls"].values()
    for row in (a, b, rival):
        h, v = (float(F(row[k])) for k in ["h", "vacuum"])
        z, p, _ = records(h, v)
        assert abs(z - float(F(row["Z"]))) < 1e-14
        low, high = map(F, row["phi"])
        assert low < p < high
    assert a["Z"] == rival["Z"] and a["Z"] != b["Z"]
    assert F(rival["phi"][0]) - F(a["phi"][1]) > F(".000155")
    first, second = [F(y) - F(x) for x, y in zip(a["qj"], b["qj"], strict=True)]
    assert first == 4 * second == F(".0005")
    assert F(b["qj"][1]) < 0


def test_differential_and_inverse_errors():
    cases = [
        (h, v, *records(h, v))
        for h, v in product([0, 0.01, 0.2, 0.25], [0, 0.01, 0.1, 0.14285])
    ]
    for a, b in combinations(cases, 2):
        dh, dv, dz, dp, db = (y - x for x, y in zip(a, b, strict=True))
        if dv == 0:
            assert db > dp > float(c.GAIN) * dh
            assert (
                abs(
                    dz
                    - dh * (1 - 7 * a[1]) / (2 * (1 - a[0] - a[1]) * (1 - b[0] - b[1]))
                )
                < 1e-14
            )
        H, V = map(F, c.widths(F(abs(dz)), F(abs(dp))))
        assert abs(dh) <= H and abs(dv) <= V


def test_vacuum_change_can_reverse_the_reading():
    a, b = records(0.01, 0), records(0.011, 0.01)
    assert b[0] < a[0] and b[1] > a[1]
    assert 0.011 / 2 - 0.01 < 0.01 / 2
