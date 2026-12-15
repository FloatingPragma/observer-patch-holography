import json
import numpy as np
import sympy as s
from . import curvature_sign as m


def test_independent_survey():
    d = m.report()
    assert d == json.loads(m.OUT.read_bytes())
    assert d["diameter_odd_slope"] == "-2"
    assert d["cross_odd_slope"] == "1/2"
    assert d["example_per_ln2"]["log_area"] == "17/2"
    assert d["example_per_ln2"]["log_volume"] == "0"


def test_spherical_control():
    # Radius chosen to hold proper volume fixed through first order.
    # Independent geodesic-distance, enclosed volume and shell area calculation.
    for k in [1.0e-5, -1.0e-5]:
        a = np.sqrt(abs(k))
        r = 1 + k / 15
        cosine, sine, inverse = (
            (np.cos, np.sin, np.arccos) if k > 0 else (np.cosh, np.sinh, np.arccosh)
        )
        d = inverse(cosine(a * r) ** 2) / a
        area = (sine(a * r) / a) ** 2
        volume = 3 * (r - sine(2 * a * r) / (2 * a)) / (2 * k)
        assert abs(volume - 1) < 2e-9
        assert abs((d / np.sqrt(2) - 1) / k + 1 / 60) < 1e-5
        assert abs((area - 1) / k + 1 / 5) < 1e-5
        assert (
            abs(
                (
                    np.log(area)
                    - 2 * np.log(volume) / 3
                    - 12 * np.log(d / (np.sqrt(2) * r)) / 5
                )
                / k
            )
            < 2e-5
        )


def test_nonmonotone_ambiguity():
    # These artificial readers agree on the two reference distances.
    u = s.Symbol("u")
    a, b = s.Rational(9, 17), s.Rational(15, 17)
    z = (u - a) / (b - a)
    f = z / 2
    g = (-z + 6 * z**2 - 4 * z**3) / 2
    for t in (a, b):
        assert f.subs(u, t) == g.subs(u, t)
        assert f.diff(u).subs(u, t) == -g.diff(u).subs(u, t) > 0
