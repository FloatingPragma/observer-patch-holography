"""Independent oscillator integration, finite sections and count reconstruction."""

import json
from math import log, sqrt
from fractions import Fraction as Q
import numpy as np
from scipy.special import roots_hermitenorm, eval_hermitenorm
from . import measure as m, bound as b

D = json.loads(m.FILE.read_bytes())
C = D["certificate"]
U = D["unit"]


def test_run():
    m.check(m.run(), D, m.TOL)


def test_quadrature():
    # Integrate normalized position wavefunctions, including both cross terms.
    x, w = roots_hermitenorm(92)
    w /= w.sum()
    c = m.c
    R = c.R
    for r in json.loads(m.prior.FILE.read_bytes())["compact"]["contacts"]:
        d = r["X"] / r["write"]
        scale = sqrt(63 * float(Q(r["projection"])) / c.NU)
        for s in r["patterns"]:
            a = r["X"] / sqrt(36 * 7 * r["N"] * c.NU)
            y = s["other"] / r["X"] * a
            u = R * y
            v = u + (R - 1) * a
            prev = 1.0
            moving = 2 / 9
            for n in range(11):
                assert (
                    abs(
                        2 * scale * (m.CHI * a * R**n).real
                        - r["write"] * float(Q(r["projection"])) * prev
                    )
                    < 1e-12
                )
                expected = (
                    d
                    * (s["other"] * moving + r["X"] * (moving - prev) / 2)
                    / (7 * r["N"])
                )
                prev, moving = moving, moving * 11 / 9 - prev

                def psi(z):
                    z = z * R**n * m.CHI
                    return np.exp(x * z - z**2 / 2 - abs(z) ** 2 / 2)

                first, t = psi(u), psi(v)
                z = w @ (first.conj() * t)

                for theta, centre, mark in [
                    (0, True, False),
                    (0, False, False),
                    (-1 / 12, False, False),
                    (0, False, True),
                ]:
                    if mark:
                        den = abs(first) ** 2 + abs(t) ** 2
                    else:
                        den = (
                            abs(first - np.exp(1j * theta) * z.conjugate() / abs(z) * t)
                            ** 2
                        )
                    p = w * den / (w @ den)
                    f, g, off = m.moments(a, y, theta, n, centre, mark)
                    assert abs(off * scale - expected * int(centre)) < 1e-12
                    h = (x - off) ** 2
                    assert abs(p @ (h * np.exp(-h / 2)) - f) < 1e-11
                    assert abs(p @ np.sin((x - off) / 2) - g) < 1e-11


def test_bound():
    from math import factorial

    x, w = roots_hermitenorm(68)
    x /= sqrt(2)
    w /= w.sum()
    basis = np.array([eval_hermitenorm(n, x) / sqrt(factorial(n)) for n in range(65)])
    F = (basis * (w * x * x / sqrt(2))) @ basis.T
    ref = np.array([[b.entry(i, j) / b.S for j in range(65)] for i in range(65)])
    assert abs(F - ref).max() < 5e-14
    angles = np.arccos(11 / 18) * C["stride"] * np.arange(11)
    phases = np.exp(1j * np.outer(angles, np.arange(65)))
    weights = np.array(C["weights"]) / 1e6
    H = F * ((phases.T * weights) @ phases.conj())
    other = [0] + list(range(2, 65))
    assert np.linalg.eigvalsh(H[other][:, other])[-1] < 0.36
    assert np.linalg.norm(H[1, other]) < 0.0041
    off = sum(
        2 * float(Q(p)) * (weights[:-j] @ weights[j:])
        for j, p in enumerate(C["pairs"], 1)
    )
    assert 0.28**2 - 0.28 * 0.736 * max(weights) - off > 0.00075


def test_uncertainty():
    patterns = [s for r in D["contacts"] for s in r["patterns"]]
    assert D["family"] == 903

    def verify(z):
        n = z["flags"]
        score = 0.736 * z["hits"] / n
        err = 0.736 * sqrt(log(2 * 903 / 0.01) / (2 * n)) + 0.0001
        assert abs(z["floor"] - U * (score - err)) < 1.001
        assert abs(z["upper"] - U * min(1.0, (score + err + 0.0041) / 0.53033)) < 1.001
        assert abs(z["score"] - np.average(z["scores"], weights=C["weights"])) < 1
        p = z["one"] / U
        if p > 0:
            assert (
                0.36 + (0.530331 - 0.36) * p + 0.0082 * sqrt(p * (1 - p))
                <= score - err + 1e-11
            )

    for s in patterns:
        assert s["change"] > 0.0176 * U
        for r in s["ages"]:
            assert r["zero"]["one"] > 0.9103 * U and r["centre"]["one"] > 0.9874 * U
            assert r["marked"]["upper"] < 0.70 * U
            for label in m.LABELS:
                verify(r[label])
    verify(D["two"])
    assert D["two"]["upper"] < 0.61 * U
