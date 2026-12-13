"""Certify the comparison on the raw joint probabilities and check both arms."""

from fractions import Fraction
import json
from math import isqrt
from pathlib import Path

import numpy as np

from ..row_13.reader import measure
from ..row_13.test_fragment_meter import above
from . import fragment_branch as b

DATA = json.loads(Path(b.__file__).with_suffix(".json").read_bytes())
ERR = 100  # 1e-11 per joint probability in the stated scale


def test_spectrum():
    assert DATA["unit"] == 10**13 and DATA["delay"] == 17
    p, x, y, v = DATA["comparison"]
    assert p == DATA["one"][0] and DATA["one"][1] == DATA["one"][3]
    above(p, 373_000_000 + 16 * ERR)
    # The octagon with vertices (1, .42) and its images contains the unit disk.
    assert 142**2 > 2 * 100**2
    for a, c in ((100, 42), (42, 100)):
        for s in (-1, 1):
            for t in (-1, 1):
                margin = [
                    800
                    * (100 * (h - 2 * w) - s * a * (2 * r - h) - t * c * (2 * i - h))
                    - 100 * h
                    for h, r, i, w in zip(p, x, y, v, strict=True)
                ]
                above(margin, 16 * ERR * (800 * 3 * (100 + a + c) + 100))
    # Replacing the intact arm by the isolated arm cannot satisfy a strict gap.
    assert max(np.array(p) - 2 * np.array(v) - abs(2 * np.array(v) - np.array(p))) <= 0


def test_means():
    p, price, *ports = DATA["pair"]
    assert min(p) > 3_760_000_000
    base, moduli = b.floor.coefficients()
    spread = 20 * (
        Fraction(price[1] - ERR, p[1] + ERR) - Fraction(price[0] + ERR, p[0] - ERR)
    )
    assert spread > Fraction(7145, 10000)
    # 104348/33215 exceeds pi. Enclose each modulus with integer arithmetic.
    cap = 2 * Fraction(104348, 33215) - 2 * Fraction(base, b.floor.UNIT)
    for k, c in enumerate(moduli):
        for j, h in enumerate(p):
            a = abs(2 * ports[k][j] - h) + 3 * ERR
            d = abs(2 * ports[k + 20][j] - h) + 3 * ERR
            cap += (
                2
                * Fraction(c, b.floor.UNIT)
                * Fraction(isqrt(a * a + d * d) + 1, h - ERR)
            )
    assert cap < Fraction(6692, 10000)
    assert spread - cap > Fraction(45, 1000)


def shared_cap(extra, bank=DATA):
    """Enclose both endpoints jointly, with one common phase per delay."""
    iv = b.floor.MPIntervalContext()
    iv.dps = 40
    extra = iv.mpf(str(extra))
    n = b.floor.N
    p, _, *ports = bank["pair"]

    def rate(x):
        return iv.mpf([x - ERR, x + ERR])

    upper = 2 * iv.pi / n + extra
    for k in range(1, n):
        h = iv.pi * k / n
        a = -(n - k) * iv.pi / (n * n)
        d = (1 + (n - k) * iv.pi / n * iv.cos(h) / iv.sin(h)) / n
        x, y = [
            (
                2 * rate(ports[k - 1][j]) / rate(p[j]) - 1,
                2 * rate(ports[n - 2 + k][j]) / rate(p[j]) - 1,
            )
            for j in range(2)
        ]
        # conj(c) R-  + c exp(ikB) R+
        u = iv.cos(k * extra)
        v = iv.sin(k * extra)
        e = a * u - d * v
        f = d * u + a * v
        r = a * x[0] + d * x[1] + e * y[0] - f * y[1]
        s = a * x[1] - d * x[0] + e * y[1] + f * y[0]
        upper += 2 * iv.sqrt(r**2 + s**2)
    return upper


def test_shared_cap():
    assert shared_cap(0) < 0.4593
    assert shared_cap(0.30) < 0.7088


def test_isolated_blank():
    blank = DATA["isolated"]
    assert shared_cap(0, blank) < 0.489
    # At one sweep the two moving returns agree. The duration meter on the
    # very same disconnected pair predicts a different characteristic value.
    assert blank["pair"][:3] == DATA["pair"][:3]
    assert blank["pair"][22] == DATA["pair"][22]
    # For each vertex z enclose Re(z R) by a projection Re(v C) of the
    # duration characteristic, |v|=1. Use integer numerators and denominators.
    g, x, y, _ = DATA["one"]
    r, s = blank["cost_ports"]
    vertices = [
        (100, -42),
        (42, -100),
        (-42, -100),
        (-100, -42),
        (-100, 42),
        (-42, 100),
        (42, 100),
        (100, 42),
    ]
    witnesses = [
        (0, -1, 1),
        (0, -1, 1),
        (-5, -12, 13),
        (-4, -3, 5),
        (-1, 0, 1),
        (-1, 0, 1),
        (-1, 0, 1),
        (0, -1, 1),
    ]
    for (a, b0), (c, d, h) in zip(vertices, witnesses, strict=True):
        assert c * c + d * d == h * h
        margin = [
            100 * (c * (2 * u - q) - d * (2 * w - q))
            - h * (a * (2 * i - q) - b0 * (2 * j - q) + 4 * q)
            for q, i, j, u, w in zip(g, x, y, r, s, strict=True)
        ]
        above(margin, 16 * ERR * (300 * (abs(c) + abs(d)) + h * (3 * 142 + 4)))


def test_calibration():
    # Independently propagate the disconnected arms as a product, and check
    # the joined records against the original split tomography, all 20 delays.
    m, _ = b.source(False)
    a, _, i, _ = b.f.half(True)
    c, _, j, _ = b.f.half(False)

    def leg(a, i):
        return np.linalg.matrix_power(a, b.DELAY)[np.ix_(i, i)]

    v = m.conj().T @ np.kron(leg(a, i), leg(c, j)) @ m
    p, x, y, w = np.array(DATA["comparison"]) / b.UNIT
    np.testing.assert_allclose(measure(v[None])[0], 2 * w - p, atol=2e-13, rtol=0)
    old = json.loads(Path(b.floor.ports.__file__).with_suffix(".json").read_bytes())
    assert old["manifest_sha256"] == DATA["manifest"]
    u = 2 * np.array(old["sweep_ports"]) / old["unit"] - 1
    z = m.conj().T @ (u[:, 0, 6:, 6:] + 1j * u[:, 1, 6:, 6:]) @ m
    for r, t in ((x, 1), (y, -1j)):
        assert np.max(abs(measure(t * z[16:17])[0] - (2 * r - p)) / p) < 5e-6
    ans = np.diagonal(b.PAIR.conj() @ z @ b.PAIR.T, axis1=1, axis2=2)
    prob, _, *ports = np.array(DATA["pair"]) / b.UNIT
    np.testing.assert_allclose(
        prob, np.sum(abs(m @ b.PAIR.T) ** 2, axis=0), atol=1e-13, rtol=0
    )
    q = np.array(ports)
    assert (
        np.max(abs((2 * (q[:20] + 1j * q[20:]) - (1 + 1j) * prob - ans) / prob)) < 5e-6
    )


def test_direct():
    b.verify(b.read(), DATA)
