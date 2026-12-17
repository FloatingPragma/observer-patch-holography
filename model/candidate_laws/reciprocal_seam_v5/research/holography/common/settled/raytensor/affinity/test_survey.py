"""Independent criteria for confirmation and ternary detection."""

import json
from fractions import Fraction as F
from itertools import product
from math import pi, sqrt

import numpy as np

from . import survey as s


def test_agreement_and_a_lossy_bit():
    # Opposite drive likelihoods at every admissible short stop.
    odds = F(2, 3)
    for pairs in range(1, 6):
        for path in product((-1, 1), repeat=2 * pairs):
            if any(path[i] == path[i + 1] for i in range(0, 2 * pairs - 2, 2)):
                continue
            if path[-1] != path[-2]:
                continue

            def probability(p, path=path):
                return p ** path.count(1) * (1 - p) ** path.count(-1)

            assert probability(F(2, 5)) / probability(F(3, 5)) == odds ** (2 * path[-1])
    # Reading just the first of a pair can merge unequal likelihood ratios.
    assert odds ** sum((1, -1)) != odds ** sum((1, 1))


def test_finite_axis_formula():
    def boundary(u):
        return sqrt(1 - u @ u)

    rng = np.random.default_rng(218)
    for _ in range(48):
        u, v = rng.uniform(-0.55, 0.55, (2, 3))
        a, b = rng.uniform(0.1, 0.9, 2)
        n = u / boundary(u) - v / boundary(v)
        opt = sqrt((1 - a) * (1 - b)) + sqrt(
            a * b * (1 + u @ v + boundary(u) * boundary(v)) / 2
        )
        for j, r in enumerate([n, *np.eye(3)]):
            e = r / np.linalg.norm(r)

            def bins(q, x, e=e):
                return np.array([q * (1 + e @ x) / 2, q * (1 - e @ x) / 2, 1 - q])

            actual = np.sum(np.sqrt(bins(a, u) * bins(b, v)))
            assert actual >= opt - 2e-15
            if j == 0:
                assert abs(actual - opt) < 2e-15


def test_held():
    data = json.loads(s.FILE.read_bytes())
    assert data == s.run()
    # Exact centre-subtraction formula from the independent polynomial on the XY chart.
    # b = u + w(1 + (w.u)/(1+gamma)).
    u = [F(3, 5), F(4, 5), F(0)]
    gamma, *w = s.m.panel.settings()[7].normal
    b = np.array(u) + np.array(w) * (1 + np.dot(u, w) / (1 + gamma))
    dot = np.dot(b, list(map(F, s.Y)))
    assert dot == F(103, 80)
    p = float(F(1, 2) - dot**2 * F(7, 128) ** 2 / 1008)
    assert (
        abs(
            s.m.source(s.m.panel.settings()[7], "sharp", s.Y, s.c.GAIN, central=True)
            - p
        )
        < 1e-14
    )
    act = p**2 / (p**2 + (1 - p) ** 2)
    q = 0.5 + 2 * sqrt(s.S2) / (3 * pi) * (act - 0.5)
    assert 0.499998 < q < 0.499999
    qlo, qhi = [
        0.5 + z * sqrt(s.S2 / 2) * (act - 0.5)
        for z in s.ref.interval(s.f.load("reference.json")["dwell"])[::2]
    ]
    assert abs(qhi - qlo) < 1.7e-11
    for arm, expected in zip(data["banks"], (q, 1 - q), strict=True):
        for j, pair in enumerate(arm["signs"]):
            for h, tilt in zip(pair, (1, -1), strict=True):
                assert sum(h["bins"]) == s.m.N
                assert 3.99999 < h["labels"] / s.m.N < 4.00001
                sig = (1 + tilt / 4 + (j == 2) / 2) / 2
                np.testing.assert_allclose(
                    np.array(h["bins"]) / s.m.N,
                    [expected * sig, expected * (1 - sig), 1 - expected],
                    atol=s.ERR + 2e-11,
                    rtol=0,
                )
            # Conditional-on-success control with no access to the blank count.
            a, b = [np.array(h["bins"][:2]) / sum(h["bins"][:2]) for h in pair]
            assert abs(np.sqrt(a * b).sum() - s.BASE[j]) < 1e-8
    table = s.summarise(data)

    def interval(key):
        val, error = table[key]
        return val - error, val + error

    for k in (1, 2, 3):
        target = 1e6 * ((2 * q) ** (k / 2) - (2 * (1 - q)) ** (k / 2))
        names = [f"mark{k}", f"gram{k}"]
        if k == 2:
            names += ["clock", "angle", "X", "Y", "Z"]
        for name in names:
            low, high = interval(name)
            assert low < target < high < 0
    assert interval("gram3")[1] < interval("mark2")[0]
    assert interval("gram2")[1] < min(interval("mark1")[0], interval("one_label")[0])
