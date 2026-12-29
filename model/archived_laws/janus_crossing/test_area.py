"""Exact sign checks for the fixed statistical volume test in RULER.md."""

import json
from fractions import Fraction as Q

import pytest
from sympy import QQ
from sympy.polys.fields import field

from . import ruler
from .area import area_correction, expansion, scalar, weights

K, z = field("z", QQ)
HALF = Q(1, 2)


def views(arm):
    data = json.loads(ruler.RECORD.read_text(encoding="utf-8"))[arm]
    assert data["correct"] == (22464 if arm else 9728)
    for t, row in enumerate(data["prefixes"]):
        homes, pair = row.split()
        assert len(homes) == 80
        assert pair == ("z" if t >= (8 if arm else 10) else "-")
        yield tuple(homes.count(k) for k in "Fxyz")


def evaluate(r, x):
    return Q(str(r.numer(x) / r.denom(x)))


def positive(r, lo, hi):
    """Certificate on the open interval by mapping a positive ray onto it."""
    assert lo < hi

    def sign(poly):
        (u,) = poly.ring.gens
        a = lo.numerator + hi.numerator * u
        b = lo.denominator + hi.denominator * u
        d = poly.degree()
        p = sum(c * a**i * b ** (d - i) for (i,), c in poly.items())
        if min(p.coeffs()) > 0:
            return 1
        assert max(p.coeffs()) < 0
        return -1

    assert sign(r.numer) == sign(r.denom)


def atanh_bounds(x):
    """Bound log((1+x)/(1-x))/2 by reducing the ratio to [1,2)."""

    def series(v):
        y = (v - 1) / (v + 1)
        low = sum(y**k / k for k in range(1, 32, 2))
        return low, low + y**33 / (33 * (1 - y * y))

    ratio = (1 + x) / (1 - x)
    power = 0
    while ratio >= 2:
        ratio /= 2
        power += 1
    return tuple(
        a + power * b for a, b in zip(series(ratio), series(Q(2)), strict=True)
    )


def curves(counts):
    return tuple(K(x) for x in weights(counts))


def test_entry_ten():
    slopes = []
    # Lower bound for atanh(z) on the positive half of the agreement line.
    h = z + z**3 / 3 + z**5 / 5
    for arm in (0, 1):
        w = curves(list(views(arm))[10])
        r, dr, dd = expansion(w, z, (1, -1, 0))
        assert not dr and r == scalar(w, z)
        s = r.diff(z)
        slopes.append(s)
        positive(-s, 0, 1)
        # Second variation of H - gain*R after calibrating on z, divided
        # by the entropy weight of z. Test z first, then opposite biases.
        axial = h * s.diff(z) / s - 1 / (1 - z**2)
        positive(axial, 0, HALF)
        assert evaluate(axial, HALF) > 0
        for f, a, b, c in [(K(1), 0, 0, 0), w]:
            positive(h * dd / s - (2 * f / (1 - z) + a + b) / (f + c), HALF, 1)
    positive(slopes[0] / slopes[1] - 13, 0, 1)


def test_all_prefixes():
    for arm in (0, 1):
        counts = list(views(arm))
        assert len(counts) == 12
        assert counts[:2] == [(0, 1, 1, 0), (0, 4, 4, 0)]
        for t in range(2, 12):
            w = curves(counts[t])
            r = scalar(w, z)
            s = r.diff(z)
            assert evaluate(s, HALF) < 0
            if (arm, t) == (1, 11):
                _, _, dd = expansion(w, z, (1, -1, 0))
                for f, a, b, c in [(K(1), 0, 0, 0), w]:
                    assert (
                        evaluate(z * dd / s - (2 * f / (1 - z) + a + b) / (f + c), HALF)
                        > 0
                    )
            else:
                h = atanh_bounds(HALF)[0]
                assert h * evaluate(s.diff(z) / s, HALF) > Q(4, 3)


def test_early_ceiling():
    """The same gain interval and reference work for either arm at entry two."""
    counts = list(views(0))[2]
    assert counts == list(views(1))[2] == (2, 8, 8, 0)
    assert list(views(0))[3:5] == [counts, counts]
    w = curves(counts)
    lo, hi = Q(989, 1000), Q(991, 1000)
    s = scalar(w, z).diff(z)
    gains = (Q(234, 100000), Q(236, 100000))
    # Positive then negative first derivative at both ends of the gain range.
    for gain in gains:
        assert -gain * evaluate(s, lo) > atanh_bounds(lo)[1]
        assert -gain * evaluate(s, hi) < atanh_bounds(hi)[0]
        positive(1 / (1 - z * z) + gain * s.diff(z), lo, hi)
    transverse = {}
    for sign in (-1, 1):
        r, dr, dd = expansion(w, z, (1, sign, 0))
        assert not dr and r == scalar(w, z)
        transverse[sign] = dd
        for gain in gains:
            positive(2 / (1 + sign * z) + gain * dd, lo, hi)
    q = area_correction(w, z, transverse)
    t = z**2
    poly = 32204800 * t**3 + 442150784 * t**2 + 126782000 * t - 289638125
    assert q.diff(z) == -256 * z * poly / (189 * (25 - 16 * t) ** 5)
    positive(-q.diff(z), Q(9, 10), 1)


@pytest.mark.parametrize("counts", [(80, 0, 0, 0), (4, 10, 9, 2), (23, 15, 12, 6)])
def test_tensor(counts):
    w = curves(counts)
    r = scalar(w, z)
    s = r.diff(z)
    assert expansion(w, z, (0, 0, 1)) == (r, s, s.diff(z))
    if counts[0] == 80:
        assert r == K(3) / 2
        assert expansion(w, z, (1, -1, 0)) == (r, 0, 0)
        # Radius-two round sphere, sectional curvature 1/4.
        assert area_correction(w, z, {-1: 0, 1: 0}) == -K(3) / 2800
