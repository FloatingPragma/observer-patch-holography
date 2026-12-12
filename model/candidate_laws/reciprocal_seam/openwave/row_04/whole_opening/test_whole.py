"""Independent propagation, integration and sector checks on the registered contacts."""

from cmath import exp, phase
from fractions import Fraction as Q
from math import factorial, pi, sqrt, cos
import json
import numpy as np
from scipy.special import eval_hermitenorm, roots_hermitenorm
from . import measure as m, vacuum as v

D = json.loads(m.FILE.read_bytes())
C = D["certificate"]
U = D["unit"]


def test_replay():
    m.check(m.run(), D, m.TOL)


def test_operator():
    x, w = roots_hermitenorm(320)
    y = np.array([eval_hermitenorm(k, x) / sqrt(factorial(k)) for k in range(128)])
    f = (y * (w * np.exp(-x * x / 2) / sqrt(2 * pi))) @ y.T
    assert (
        max(abs(f[n, k] - v.entry(n, k) / v.S) for n in range(40) for k in range(128))
        < 3e-14
    )
    indices = np.arange(128)
    A = (
        f
        * sum(
            w * m.R ** (5 * j * (indices[:, None] - indices))
            for j, w in enumerate(C["weights"])
        )
        / 1e6
    )
    assert np.linalg.eigvalsh(A[1:, 1:])[-1] < float(Q(C["row"]))
    assert np.linalg.norm(A[0, 1:]) < float(Q(C["leak"]))


def test_release_and_clocks():
    passed = 0
    r = m.R
    assert 6 * abs(phase(r)) < 2 * pi < 7 * abs(phase(r))
    assert cos(phase(r) / 2) > 0.89
    for c, o in zip(m.prev.c.rows(False), D["contacts"], strict=True):
        p = 1 / (7 * c["N"])
        a = c["X"] * sqrt(p / (36 * m.NU))
        assert np.exp(-1.89 * a * a) < 0.959
        assert np.exp(-2 * a * a) > 0.94
        for s in o["patterns"]:
            b = s["other"] * sqrt(p / (36 * m.NU))
            u = y = complex(b)
            theta = 0.0
            stationary = (9 - c["X"] * (c["X"] + 2 * s["other"]) * p) / 108
            d = (r - 1) * a
            for n in range(max(m.AGES) + 1):
                if n in m.AGES:
                    z = exp(
                        -(abs(y - u) ** 2) / 2 + 1j * (theta + (u.conjugate() * y).imag)
                    )
                    k = s["records"][m.AGES.index(n)]
                    assert abs(z - complex(*k["sign"]) / U) < 1e-10
                    loss, lower, upper = [k["bounds"][i] / U for i in (1, 3, 4)]
                    assert loss < 0.001081 and 0.988 < lower <= 1
                    passed += lower > upper
                    if n in (2, 3, 4, 5, 150):
                        assert lower > upper
                theta += -stationary + a * a * r.imag + ((r * y).conjugate() * d).imag
                u, y = r * u, r * y + d
            volt = [1.0, 2 / 9]
            while len(volt) < 54:
                volt.append(11 / 9 * volt[-1] - volt[-2])
            sigma = sqrt(63 * float(Q(c["projection"])) / m.NU)
            gap = c["X"] / c["write"] * p / sigma
            terms = [
                w * np.exp(-((gap * x * (volt[5 * j] - volt[5 * j + 3])) ** 2) / 4)
                for j, w in enumerate(C["weights"])
                for x in (s["other"], s["other"] + c["X"])
            ]
            assert abs(sum(terms) / 2e6 / sqrt(2) - s["frozen_score"] / U) < 1e-10
            assert s["frozen_votes"] / m.N + 2 * m.errors(m.N)[0] < 0.7
            assert all(abs(2 * t / m.N - 1) < m.errors(m.N)[1] for t in s["marked"])
            mu = (b + a) ** 2
            flip = sum(np.exp(-mu) * mu**i / factorial(i) for i in range(2, 20))
            assert abs(flip - s["flip_prob"] / U) < 1e-10
            assert s["flip_failures"] > 3700
        assert o["through_two"] / U > 0.9989
    assert passed == 295


def test_banks():
    for bits, threshold in [(24, 0.96), (27, 0.98)]:
        s, t = m.errors(2**bits)
        e = m.blank_loss(m.BASE - 2 * s)
        assert (
            1 - (2 * e + 2 * sqrt(2) * t + 2 * sqrt((1 - 0.94**2) * e)) / 1.88
            > threshold
        )


def test_two_conventions_and_fixed_redefinitions():
    gaps = []
    for r, c in zip(m.prev.c.rows(False), D["contacts"], strict=True):
        a = r["X"] / sqrt(36 * 7 * r["N"] * m.NU)
        for s in c["patterns"]:
            radii = []
            for k in s["records"]:
                e, t = [k["bounds"][i] / U for i in (1, 2)]
                assert t > 0.94323
                assert t * t * (1 - np.exp(-a * a)) - 4 * e > 0.016716
                if k["age"]:
                    assert (
                        t * t * (1 - np.exp(-a * a * abs(m.R ** k["age"] - 1) ** 2))
                        - 4 * e
                        > 0.007115
                    )
                x = 2 * k["counts"][1] / m.N - 1 - m.errors(m.N)[1]
                if k["age"] <= 6:
                    assert x > 0
                    radii.append(2 * sqrt(e) / x)
            if not s["other"] and not any(s["bits"]):
                dist = sqrt(1 - np.exp(-a * a * 7 / 9))
                gaps.extend(dist - x - y for x, y in zip(radii, radii[1:]))
    assert len(gaps) == 156 and min(gaps) > 0.01425
