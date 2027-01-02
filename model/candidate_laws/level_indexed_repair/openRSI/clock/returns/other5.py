"""An unmatched interval control using rational enclosures on a whole bracket."""

from fractions import Fraction as Q
from math import isqrt


def uv(n):
    x, y = -2 * n + Q(1, n), -n + Q(2, n)
    return x + y, y - x


def sqrt_down(v):
    assert v > 0
    return Q(isqrt(v * 10**24 // 1), 10**12)


def sqrt_up(v):
    return sqrt_down(v) + Q(1, 10**12)


def enclose(lo, hi):
    # The suffixes l and h denote rational lower and upper bounds.
    (u1, v1), (u2, v2), (u3, v3), (u4, v4), (u5, v5) = map(uv, (9, 8, 7, 10, 5))
    s = (u2 - u1) / 2
    a = (v1 - v2) / (2 * s)
    c = (v2 - v3) / (u3 - u2)
    d = (u5 - u4) / 2
    g = (v4 - v5) / (2 * d)
    assert 0 < c < a and 0 < g and max(a * a, g * g) < lo <= hi < 1
    yl, yh = [((u3 - u1) * t - c * (v1 - v3)) / (2 * (a - c)) for t in (lo, hi)]
    assert yl > 0 and yl * yl / hi > s * s
    hl = sqrt_down((lo - a * a) * (yl * yl / hi - s * s))
    hh = sqrt_up((hi - a * a) * (yh * yh / lo - s * s))
    zl = sqrt_down(lo * (d * d + hl * hl / (hi - g * g)))
    zh = sqrt_up(hi * (d * d + hh * hh / (lo - g * g)))
    qfl, qfh = (v1 + v2) / 2 - yh, (v1 + v2) / 2 - yl
    rfl, rfh = (u1 + u2) / 2 + a * yl / hi, (u1 + u2) / 2 + a * yh / lo
    qrl, qrh = (v4 + v5 + 3) / 2 - zh, (v4 + v5 + 3) / 2 - zl
    rrl, rrh = (u4 + u5 - 1) / 2 + g * zl / hi, (u4 + u5 - 1) / 2 + g * zh / lo
    # Check the correct branch, positive waits and physical tail.
    assert u3 < rfl and v3 > qfh and u5 - Q(1, 2) < rrl and v5 + Q(3, 2) > qrh
    cfl, cfh = (rfl - qfh) / 2, (rfh - qfl) / 2
    dfl, dfh = (rfl + qfl) / 2, (rfh + qfh) / 2
    crl, crh = (rrl - qrh) / 2, (rrh - qrl) / 2
    drl, drh = (rrl + qrl) / 2, (rrh + qrh) / 2
    assert dfl > crh and drl > cfh
    # Physical W at forward emission and at registration, then reverse.
    assert (u1 - v1) / 2 - cfh - hh / 2 > -30 and (u3 + v3) / 2 - crl + hh / 2 < 0
    assert (u4 - v4) / 2 - 1 - crh + hl / 2 > -30 and (u5 + v5) / 2 + Q(
        1, 2
    ) - cfl - hl / 2 < 0
    # At any root L=E_F-q_F-tH/(1-t), |z|=H/(1-t).
    LL = Q(401, 4) - qfh - hi * hh / (1 - hi)
    LH = Q(401, 4) - qfl - lo * hl / (1 - lo)
    ZH = hh / (1 - hi)
    assert 97 < LL <= LH < 98 and ZH < 2
    assert Q(1, 19900) < 4 * lo / (1 - lo) / (LH * LH)
    assert 4 * hi / (1 - hi) / (LL * LL - ZH * ZH) < Q(1, 10000)
    return qfl - qrh + 1 + 2 * lo * hl / (1 - lo), qfh - qrl + 1 + 2 * hi * hh / (
        1 - hi
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    lo, hi = Q(10916, 100000), Q(10917, 100000)
    assert enclose(lo, lo)[0] > Q(2, 10000)
    assert enclose(hi, hi)[1] < -Q(2, 10000)
    enclose(lo, hi)
    # The original solution is exact on all five points.
    for n in (9, 8, 7, 10, 5):
        u, v = uv(n)
        assert v * v == u * u / 9 + 4
        if n in (9, 8, 7):
            assert -30 < (u - v) / 2 - 1 < (u + v) / 2 + 1 < (u + v) / 2 + 2 < 0
        else:
            assert -30 < (u - v) / 2 + 1 < (u + v) / 2 - 1 < (u + v) / 2 - Q(1, 2) < 0
    assert Q(1, 2) / (100**2 - Q(9, 4) ** 2) < Q(1, 19900)
    print("Two negative z solutions, with b^2 on opposite sides of 1/19900")
