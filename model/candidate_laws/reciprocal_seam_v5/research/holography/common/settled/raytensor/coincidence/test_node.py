"""Compare the unmodified H source with two spatial derivatives of the A,C ruler."""

from fractions import Fraction as F
from math import sqrt

import numpy as np
from mpmath import mp

from . import overlap, reader

D = overlap.equal.D


def test_lift_and_registered_admissions():
    assert reader.panel.sky.registration()["manifest"] == overlap.equal.SHA
    xp, xm = reader.panel.settings()[1:3]
    assert xp.normal == (F(5, 4), F(3, 4), 0, 0)
    assert xm.normal == (F(5, 4), F(-3, 4), 0, 0)
    # Project increasing X in each spatial cut, at the common Y aperture.
    ep = np.array([F(3, 4), F(5, 4), 0, 0])
    em = np.array([F(-3, 4), F(5, 4), 0, 0])
    assert tuple((8 * ep - 17 * em) / 15) == xm.normal
    cov = np.array([1, F(3, 5), F(4, 5), 0])
    assert ep @ cov == F(3, 2) and em @ cov == 0
    y = np.array([0, 1 / sqrt(6), 0])
    b2 = F(4, 5) ** 2 / 6
    for f, factor in [(xm, 0), (xp, F(9, 4))]:
        assert (cov @ f.normal) ** 2 - 6 * b2 == factor
        source = reader.source(f, "sharp", y, float(D))
        ruler = reader.source(f, "sharp", y, float(D), central=True)
        assert abs(source - 0.5 - float(D**2 * factor / 6048)) < 1e-14
        assert abs(ruler - 0.5 + float(D**2 * b2 / 1008)) < 1e-14
        assert reader.source(f, "shuffle", y, float(D), central=True) == 0.5


def direct(E):
    """Differentiate the two spatial mark rules. No ambient field equation."""
    r = 1 / mp.sqrt(6)
    z = 4 / (3 * mp.pi)

    def ruler(sign, x, y, w):
        s = mp.sqrt(1 - x * x - y * y - w * w)
        b = 3 * (1 + sign) * x / 4 + 4 * y / 5
        active = mp.mpf("0.5") - E * b * b / 28
        equal = active**2 / (active**2 + (1 - active) ** 2)
        return (1 + z * s * (equal - mp.mpf("0.5"))) ** (-mp.mpf("0.5"))

    def dd(sign, axis, order):
        def line(h):
            coords = [mp.mpf(0), r, mp.mpf(0)]
            coords[axis] += h
            return ruler(sign, *coords)

        return mp.diff(line, 0, order)

    u = ruler(-1, mp.mpf(0), r, mp.mpf(0))
    dx, dy, dw = [dd(-1, i, 1) for i in range(3)]
    dxx, dyy, dww = [dd(-1, i, 2) for i in range(3)]
    assert abs(dy - dd(1, 1, 1)) < mp.mpf("1e-44")
    normal = (8 * dd(1, 0, 1) - 17 * dx) / 15
    # The Y slope also includes ds/dY. Restore it from the measured opening.
    assert abs(normal - dy - r * (u**3 - u) / (2 * (1 - r * r))) < mp.mpf("1e-44")
    lap = dxx + (1 - r * r) * dyy + dww - 3 * r * dy
    grad = dx * dx + (1 - r * r) * dy * dy + dw * dw
    intrinsic = 3 * (u * u - 1) + 2 * u * lap - 3 * grad
    return intrinsic, 3 * normal**2


def residual(E):
    """One arm and signed difference by the closed overlap calculation."""
    s2 = mp.mpf(5) / 6
    z = 4 / (3 * mp.pi)
    x = E * 8 / (75 * 14)
    y = x * x
    t = z * mp.sqrt(s2) * x / (1 + y)
    a = 2 * (1 - y) / (1 + y)
    A = 40 * y * (3 - y) / (1 + y) ** 2
    K = 3 / (4 * s2) - 3 * (1 + a) ** 2 / 4 + 9 * a * a
    single = -A * t / (1 - t) ** 2 + t * t * (K - 3 * (1 - t)) / (1 - t) ** 3
    signed = (
        t
        * (-A * (1 - t**4) + t * t * (K * (3 + t * t) - 6 * (1 - t * t)))
        / (1 - t * t) ** 3
    )
    return single, signed


def test_assembled_node():
    with mp.workdps(55):
        assert abs(sum(direct(mp.mpf(0)))) < mp.mpf("1e-45")
        for d in [D, F(1)]:
            E = mp.mpf(d.numerator) ** 2 / d.denominator**2 / 36
            pos, neg = direct(E), direct(-E)
            single, signed = residual(E)
            assert abs(sum(pos) - single) < mp.mpf("1e-45")
            assert abs((sum(pos) - sum(neg)) / 2 - signed) < mp.mpf("1e-45")
            assert 0 < pos[0] < pos[1] < single
            assert signed < 0
            if d == D:
                assert mp.mpf("1.6327e-12") < single < mp.mpf("1.6328e-12")
                assert mp.mpf("-1.0545e-17") < signed < mp.mpf("-1.0544e-17")
