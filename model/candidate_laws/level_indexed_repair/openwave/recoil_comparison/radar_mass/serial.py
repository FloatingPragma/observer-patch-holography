"""Infer the two target weights and a projectile mass from one ABA pulse."""

from fractions import Fraction as F
from itertools import product


def hit(u, v, target, a):
    """Return the new radar factor and the projectile on the reversed axis."""
    assert min(u, target, a) > 0 and v >= 0
    assert u > a * a * v  # A pulse approaching from behind overtakes the target.
    b = (target * a + u) / (target + a * v)
    assert b > a
    new_u, new_v = u / (a * b), a * b * v
    assert (
        new_u > new_v
    )  # Actual reversal in the laboratory can be checked independently.
    assert target * a + u == target * b + new_v
    assert target / a + v == target / b + new_u
    assert new_u * new_v == u * v
    return b, new_u, new_v


def observations(u, v, m_b, original):
    d, q, w = hit(u, v, F(1), F(1))
    s, q, w = hit(q, w, m_b, F(1))
    a = d if original else F(1)
    t, q, w = hit(q, w, F(1), a)
    next_b, _, _ = hit(q, w, m_b, F(1))
    return d, s, a, t, next_b


def infer(d, s, a, t):
    assert min(d, s, t) > 1 and a >= 1
    P = d * s
    coef = a * P * t - d / P
    delta = a + (d - 1) / P - t
    assert coef > 0 and delta >= 0
    v = delta / coef
    u = d * (1 + v) - 1
    m_b = (1 - 1 / d - (P - 1) * v) / (s - 1)
    assert m_b > 0 and u / (P * a * t) > P * a * t * v
    return u, v, m_b


def enclose(dates, eps, original):
    (dl, dh), (sl, sh), (tl, th) = [(x - eps, x + eps) for x in dates]
    assert min(dl, sl, tl) > 1
    al, ah = (dl, dh) if original else (F(1), F(1))
    Plo, Phi = dl * sl, dh * sh
    denlo, denhi = al * Plo * tl - dh / Plo, ah * Phi * th - dl / Phi
    dlo, dhi = al + (dl - 1) / Phi - th, ah + (dh - 1) / Plo - tl
    if denlo <= 0 or dhi < 0:
        raise ValueError("Unresolved coefficient or inadmissible radar factors")
    vl, vh = max(0, dlo) / denhi, dhi / denlo
    ul, uh = dl * (1 + vl) - 1, dh * (1 + vh) - 1
    # Numerator is the same positive invariant B*(s-1) throughout the physical box.
    bl = max(0, 1 - 1 / dl - (Phi - 1) * vh) / (sh - 1)
    bh = (1 - 1 / dh - (Plo - 1) * vl) / (sl - 1)
    return (ul * vl, uh * vh), (bl, bh)


def checks():
    for original, v, m in product(
        (True, False), (F(0), F(1, 256), F(1, 128)), (F(1), F(2), F(3))
    ):
        u = F(1, 2)
        d, s, a, t, new_b = observations(u, v, m, original)
        ui, vi, b = infer(d, s, a, t)
        assert (ui, vi, b) == (u, v, m)
        P3 = d * s * a * t
        assert new_b == (b + ui / P3) / (b + vi * P3)
        assert (v == 0) == (t == a + (d - 1) / (d * s))
        ms, bind = enclose((d, s, t), F(1, 10**6), original)
        assert ms[0] <= u * v <= ms[1] and bind[0] <= m <= bind[1]

    assert observations(F(1, 2), F(1, 128), F(2), True) == (
        F(64, 43),
        F(12857, 11072),
        F(64, 43),
        F(2636001, 1512641),
        F(895862831233, 863399119680),
    )

    # The same pulse can also overtake the ORIGINAL B after hitting the original A.
    u, v, m = F(1, 2), F(1, 128), F(2)
    d, u1, v1 = hit(u, v, F(1), F(1))
    s, u2, v2 = hit(u1, v1, m, F(1))
    t, u3, v3 = hit(u2, v2, F(1), d)
    ui, vi, mhat = infer(d, s, d, t)
    P3 = d * s * d * t
    b4, _, _ = hit(u3, v3, m, s)
    assert (
        b4 == (mhat * s + ui / P3) / (mhat + s * P3 * vi) == F(96620115881, 81007281945)
    )

    # Without the overtaking check this formally possible third impact cannot occur.
    u, v = F(1), F(1, 16)
    d, q, w = hit(u, v, F(1), F(1))
    _, q, w = hit(q, w, F(2), F(1))
    assert q <= d * d * w

    # Resolution designs, not native mass readings: synthesize three radar intervals.
    for m in map(F, ("938.3", "939.6")):
        anchor = F("0.511")
        d, s, _, t, _ = observations(F(1), F(0), m / anchor, False)
        _, (lo, hi) = enclose((d, s, t), F(1, 10**8), False)
        lo, hi = lo * anchor, hi * anchor
        assert m - F("0.05") < lo <= m <= hi < m + F("0.05")
        print(
            f"{float(m):.1f} MeV with ±1e-8 in each Doppler factor: "
            f"{(lo * 1000).__floor__() / 1000:.3f}–{(hi * 1000).__ceil__() / 1000:.3f} MeV"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    checks()
