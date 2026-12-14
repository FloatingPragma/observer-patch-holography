from fractions import Fraction as F
from itertools import product
import json
from math import sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import paired_shells as s


def test_input_and_code():
    saved = json.loads(s.OUT.read_bytes())
    assert saved == s.read()
    _, cases = s.pc.samples()
    for tag in ("A", "B"):
        inner = s.src.o.region(cases[tag], 1, 3)
        # Direct average of all coded outputs, independent of the erasure formula.
        pooled = 0
        for n, w in zip(s.pc.TURNS, s.pc.PROBS, strict=True):
            for v in s.pc.axes():
                u = np.kron(s.pc.pulse(v, n), np.eye(9))
                pooled += w * (u @ inner @ u.conj().T) / 12
        chi = s.pc.entropy(pooled) - s.pc.entropy(inner)
        assert abs(chi - saved["inner_entropy_information"][tag][1] / s.UNIT) < 1e-10
    assert saved["proper_area_observed"] is None
    assert saved["mass_observed"] is None


def geometry(x, y, k, ha, lam, mismatch=0):
    def f(h, z):
        return 1 - h / z - lam * z * z

    def integrate(h, start, end, n):
        return quad(lambda z: z**n / sqrt(f(h, z)), start, end, epsabs=1e-13)[0]

    left = integrate(ha, x, k, 2)
    hb = brentq(
        lambda h: integrate(h, y, 1, 2) - left - mismatch * (1 - x * x), ha, 0.23 * x
    )
    assert min(f(hb, z) for z in [x, y, k]) >= 0.81
    length = integrate(hb, y, 1, 0) / integrate(ha, x, k, 0)
    clock = sqrt(f(hb, 1) / f(hb, y) * f(ha, x) / f(ha, k))
    return hb, length, clock


def test_zero_offset_and_regular_interiors():
    x = sqrt(0.05381012455 / 0.16109785038)
    k = sqrt(0.16431080111 / 0.16109785038)
    ha = 0.04
    hb, length, clock = geometry(x, x, k, ha, 0)
    assert 0.09371 < hb < 0.09372 and length > 1.015 and clock > 1.0119

    # Smooth centre. Match the inner volumes too, keeping the two different masses.
    def volume(h, mix):
        return quad(
            lambda r: r * r / sqrt(1 - (h / x) * ((1 - mix) * r**2 + mix * r**12)), 0, 1
        )[0]

    t = brentq(lambda mix: volume(hb, mix) - volume(ha, 0), 0, 1)
    assert 0 < t < 1
    assert (k**3 - 1) / 3 > 100 * float(s.VOL) * (1 - x * x)


def test_common_offset_and_error_corners():
    for offset, sign, lam, m in product(
        [-0.03, 0, 0.1, 1, 100], [-1, 1], [0, 0.01], [-0.0001, 0.0001]
    ):
        a = 0.16431080111 + offset + sign * 1e-6
        b = 0.16109785038 + offset - sign * 1e-6
        x = sqrt((0.05381012455 + offset - sign * 1e-6) / b)
        y = sqrt((0.05381012455 + offset + sign * 1e-6) / b)
        k = sqrt(a / b)
        h, length, clock = geometry(x, y, k, 0.01, lam, m)
        assert 0.0433 < h - 0.01 < 0.0681
        assert clock > 1 + 0.0064 * (1 - x * x)
        if offset == 0:
            assert clock > 1.0119 and length > 1.0075
        D = 2 * max(512, int(314 / (1 - x * x)) + 1)
        assert clock > ((D + 1) / (D - 1)) ** 2


def test_clock_ledger():
    data = json.loads(s.OUT.read_bytes())
    dh = F(data["affine"]["compactness"][0])
    assert F(".0433") < dh
    assert (
        F(".0433") * (F(".81") * (1 - F(".000019")) / 2 - F(".0103"))
        - F(".19") * (F(".015") + F(".006"))
        - F(".01") * F(".000019")
        > F("1.0064") ** 2 - 1
    )


def test_clock_to_contraction_without_matching():
    assert F("1.00224") * F("1.000048") < F("1.0024")
    a, b, c = s.volume_loss(F("1.0024"))
    assert a > F(".0245") and b > F(".006") and c > F(".0197")
    assert 1 / (1 + F(".9") * F(".9976")) < F(".527")
    # Flat space with no change of mass can pass the clock and lose volume.
    for offset in [-0.03, 0, 0.1, 1, 100]:
        x = sqrt((0.05381012455 + offset) / (0.16109785038 + offset))
        k = sqrt((0.16431080111 + offset) / (0.16109785038 + offset))
        loss = (k**3 - 1) / (k**3 - x**3)
        assert loss > float(c)
        if offset == 0:
            assert loss > float(a)
        if (1 - x) / x >= 0.5:
            assert loss > float(b)
