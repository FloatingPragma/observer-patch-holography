"""Check the detector, exact certificate and actual release comparisons."""

import json
from fractions import Fraction as F
import numpy as np
from scipy.linalg import expm
from ...runner import check
from . import independent, quartet, flight, ordered
from .law import Record, G, build


def test_bound():
    assert independent.certificate() == (123063, 146421, 867918)
    r = quartet.report()
    check(r, json.loads(quartet.OUT.read_text()))
    assert r["retention"]["96"] > 0.996 and float(F(r["whole_control_64"])) < 0.033
    assert r["displacement"]["4"] > 0.85
    last, prev = 55, F(1)
    for n, t in ((64, 6432), (72, 3173), (79, 1636), (86, 928), (93, 628)):
        z = F(t, 10000)
        d = F(last + 1, 108) - F(4431, 10000)
        assert d * z**2 > F(1835, 100000) * z + F(15708, 10000) * prev / (n - last) ** 2
        last, prev = n, z**2
    assert prev < F(4, 1000)


def test_small_flight():
    r = flight.trajectory()
    check(r, json.loads(flight.OUT.read_text()))
    f = r["cases"]["forward"]
    b = r["cases"]["reverse"]
    assert f[3]["centre"] - f[0]["centre"] > 1
    assert b[3]["centre"] - b[0]["centre"] < -1
    assert f[3]["within_sixteen"] > 0.99 and f[-1]["within_sixteen"] < 0.9
    assert f[-1]["within_ten"] > r["cases"]["no_electric"][-1]["within_ten"] + 0.2
    np.testing.assert_allclose(r["colour"], [1, 1 / 6])


def test_ordered_vs_literal_all_words():
    data = ordered.run()
    check(data, json.loads(ordered.OUT.read_text()))
    for p in (0, 1):
        assert sum(data["bounds"][p]["zero_internal_cuts"].values()) == 162
        readings = ordered.propagate(p)
        assert readings[4]["relative"] > 0.99 and readings[-1]["relative"] < 0.57
        for w in ordered.patterns(p):
            f = np.array(ordered.prefix(w))
            for bg in (0, -2):
                start = Record((0,) + w, tuple(f[:-1] + bg), (0,) * 9)
                words, _, _, h = build(start, tuple((i, i + 1) for i in range(9)))
                assert [x.tags.index(0) for x in words] == list(range(10))
                prices = (f + bg) ** 2
                v = (prices[1:9].sum() + prices) / 108
                lap = np.diff(np.eye(10), axis=0)
                a = expm(-2j * h.toarray())[:, 0]
                b = expm(-2j * (G * lap.T @ lap + np.diag(v)))[:, 0]
                np.testing.assert_allclose(a, b, rtol=0, atol=2e-13)
