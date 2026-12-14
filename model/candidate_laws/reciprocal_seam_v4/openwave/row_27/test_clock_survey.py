"""Compare the radial survey with direct differentiation of both optical profiles."""

from fractions import Fraction as Q
import json
from math import sqrt

from scipy.integrate import quad

from . import clock_survey as s
from ..row_26.history_check import compare


def original(key):
    b = (162 - 7 * (5670 / 89) / 3) * 84 / 125

    def integrand(x):
        u = 2 * x - 3
        h_prime = b * 30 * (x - 1) ** 2 * (2 - x) ** 2
        bump_prime = (1 - u**2) ** 2 * (1 - 7 * u**2)
        n_prime = {
            "base": 0,
            "old": 4000 * bump_prime,
            "blind": 320000
            * ((u**2 - 3 / 11) * bump_prime + 2 * u**2 * (1 - u**2) ** 3),
        }[key]
        return (1 / sqrt(x * x - 0.25) - s.W2) * (n_prime + h_prime) / 2

    return quad(integrand, 1, 2)[0]


def test_replay_and_resolution():
    data = json.loads(s.OUT.read_bytes())
    compare(s.read(), data, ("estimate", "lower", "upper"))
    rows = data["synthetic"]
    assert rows["base"]["lower"] > 0 > max(rows["old"]["upper"], rows["blind"]["upper"])
    assert data["observed_survey"] is None
    for key in rows:
        j = original(key)
        for seed in (0, 1, s.SEED):
            assert abs(s.survey(key, seed=seed) - j) + s.ERROR * s.GAIN < s.bound()
        # Existing stations on either boundary detect none of the changes.
        assert s.score(key, 1) == 0
        assert s.score(key, 2) == s.score("base", 2)


def test_rational_bounds():
    # w1 - w2 < .6384, using 1/sqrt(3) < .57736, 1/sqrt(15) > .25819.
    assert 3 * 57736**2 > 10**10 > 15 * 25819**2
    d = Q(6384, 10000)
    assert d**2 * Q(15, 4) ** 3 / 4 < Q(232, 100) ** 2
    assert d**2 * Q(15, 4) ** 2 * Q(33, 4) / 8 < 6
    # Bound the first derivative of u (u²-3/11) (1-u²)^3 term by term.
    assert Q(3, 11) + Q(54, 11) * Q(4, 27) + Q(9, 16) < 2
    # Its second derivative uses a convex quadratic on [0,1].
    assert 60 - Q(360**2, 4 * 396) > -96
    assert 60 - 360 + 396 == 96
    assert Q(192, 11) < 18
    assert 11520054 * Q(232, 100) ** 2 + 640017 * 6 < s.CURVATURE
    assert d / 2 * (Q(1, 4) + Q(s.CURVATURE, 12 * s.BINS**2)) < Q(499, 1000)


def test_paired_rule_sharp_for_quadratic():
    assert abs(s.radius(0) - 1) < 1e-14 and abs(s.radius(1) - 2) < 1e-14
    # Curvature 1, limiting pair at both ends of each stratum.
    for n in (1, 2, 7):
        estimate = sum(Q(i**2 + (i + 1) ** 2, 4 * n**3) for i in range(n))
        assert estimate - Q(1, 6) == Q(1, 12 * n**2)
