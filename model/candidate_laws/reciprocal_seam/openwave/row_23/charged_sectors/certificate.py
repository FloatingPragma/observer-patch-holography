"""Rational spectral isolation and response enclosures on two infinite guides."""

from fractions import Fraction as F
from math import floor, ceil

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import eigsh, spsolve

from .operator import Domain, row

UNIT = 10**14
EPS = F(1, 10**10)
ERR = F(1, 10**5)


def band(a, b, places=8):
    p = 10**places
    return [floor(p * a) / p, ceil(p * b) / p]


def cluster():
    # The adjacent part has an exact two-by-two block at each contact and winding.
    # The opposite ordering at edge 9 has another value of the last flux.
    count = 0
    level = F(87, 5)  # 17.4
    for c in range(10):
        lower = (c + 1) % 10
        for b in range(-7, 8):
            key = (c, lower, b)
            d, links = row(key)
            (flip,) = [z for z in links if z[:2] == (lower, c)]
            e, _ = row(flip)
            a, x = F(d, 18) - level, F(e, 18) - level
            assert a + x > 0
            count += a * x < F(1, 4)
            assert a * x != F(1, 4)
    assert count == 2
    # If |b|>=8, every field has magnitude at least 5 for key and
    # at least 4 on its transposed partner (one changed edge).
    assert 16 + F(10 * 4**2, 18) > level
    assert F(173, 10) + 1 / (F(32) - F(173, 10)) < level


def colour():
    # Shift includes both load disagreements and the common exchange diagonal.
    for end in (0, 1, 2):
        e = F([16150, 16295, 16400][end], 1000)
        for lower in (True, False):
            a, b, neg = F(0), F(1), 0
            for n in range(-32, 33):
                w, r = divmod(n, 10)
                h = 17 + F(10 * w * w + 2 * w * r + r, 18) - e
                if lower and abs(n) == 32:
                    h -= F(1, 2)
                t = h * b - a / 4
                assert t
                neg += (t < 0) != (b < 0)
                a, b = b, t
            assert neg == end + 1
        assert 17 + F(33**2, 180) - F(3, 2) > e


def sqnorm(x):
    return sum(v * v for v in x)


def squared_error(dom, coef, x, y, rate, rhs):
    # || (H-e+i rate)(x+i y) - rhs ||², all vectors and e scaled by UNIT.
    # Include every exterior coefficient where the vector is zero.
    p, q = rate.numerator, rate.denominator
    rx = dom.apply18(x)
    ry = dom.apply18(y)
    a, b = 18 * q * coef, 18 * p * UNIT
    for i in range(len(x)):
        rx[i] = q * UNIT * (rx[i] - 18 * rhs[i]) - a * x[i] - b * y[i]
        ry[i] = q * UNIT * ry[i] - a * y[i] + b * x[i]
    for i in range(len(x), len(rx)):
        rx[i] *= q * UNIT
        ry[i] *= q * UNIT
    return F(sqnorm(rx) + sqnorm(ry), (18 * q * UNIT**2) ** 2)


def integer(x):
    return [round(UNIT * float(a)) for a in x]


def witness(mixed, limit=54):
    dom = Domain(mixed, limit)
    e, v = eigsh(
        dom.h,
        k=3,
        sigma=16.0,
        which="LM",
        v0=np.random.default_rng(23).normal(size=len(dom.states)),
        tol=1e-14,
    )
    vectors = []
    for i, parity in enumerate((1, -1)):
        h = (v[:, i] + parity * v[dom.reverse, i]) / 2
        if h[dom.initial] < 0:
            h = -h
        vectors.append(integer(h / np.linalg.norm(h)))
    return dom, integer(e), vectors


def certify(mixed):
    if mixed:
        cluster()
    else:
        colour()
    dom, energy, vec = witness(mixed)
    ground, excited = vec
    e0, e1 = energy[:2]
    empty = [0] * len(ground)
    for i, (a, x) in enumerate(zip([e0, e1], vec)):
        assert abs(sqnorm(x) - UNIT**2) < UNIT**2 // 10**11
        assert all(x[k] == (-1) ** i * x[r] for k, r in enumerate(dom.reverse))
        err = squared_error(dom, a, x, empty, F(0), empty)
        assert err < EPS**2, float(err)
    assert F(e1 - e0, UNIT) > F(26, 1000)
    assert F(e1, UNIT) < (F("17.25") if mixed else F("16.28"))
    gap = F(e1 - e0, UNIT)
    xx = [n * g for n, g in zip(dom.axis, ground)]
    assert sqnorm(xx) < 4 * UNIT**2
    mu = abs(F(sum(x * y for x, y in zip(xx, excited)), UNIT**2))
    mlo, mhi = (mu - F(3, 10**6)) ** 2, (mu + F(3, 10**6)) ** 2
    assert mu > F(1, 10)
    delta = 4 * EPS
    err = F(4, 10**6)
    min_first = mlo / (45 * (gap + err))
    max_first = mhi / (45 * (gap - err))

    def screening(rate):
        rate = F(rate)
        # The operator commutes with reflection and the RHS is odd.
        matrix = dom.h + eye(len(ground), format="csc") * (
            1j * max(float(rate), 1e-7) - e0 / UNIT
        )
        z = spsolve(matrix, np.array(xx, dtype=float) / UNIT)
        z = (z - z[dom.reverse]) / 2
        a, b = integer(z.real), integer(z.imag) if rate else empty
        assert all(a[k] == -a[r] and b[k] == -b[r] for k, r in enumerate(dom.reverse))
        assert sqnorm(a) + sqnorm(b) < (100 * UNIT) ** 2
        residual = squared_error(dom, e0, a, b, rate, xx)
        assert residual < F(1, 10**16), float(residual)
        value = F(sum(x * y for x, y in zip(xx, a)), 45 * UNIT**2)
        return value - ERR, value + ERR

    static = screening(0)
    rates = [F(0), F("0.5"), F("0.8")]
    crossing = [F(".655"), F(".657")] if mixed else [F(".153"), F(".155")]
    assert screening(crossing[0])[0] > static[1] / 2
    assert screening(crossing[1])[1] < static[0] / 2
    return dict(
        gap=band(gap - delta, gap + delta),
        strength=band(mlo, mhi),
        first_static_reduction=band(min_first, max_first),
        first_fraction=band(min_first / static[1], max_first / static[0]),
        half=[float(t) for t in crossing],
        reduction={str(t): band(*screening(t)) for t in rates + crossing},
    )


if __name__ == "__main__":
    import json

    for mixed in (False, True):
        print(json.dumps(certify(mixed), indent=2))
