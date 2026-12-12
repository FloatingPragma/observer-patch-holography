"""Sharp four-clock test. Use integer polynomials and rational witnesses."""

from fractions import Fraction as F
from mpmath import mp
import sympy as sp


def need(ok):
    if not ok:
        raise ArithmeticError("Star certificate")


def cheb(c, n):
    z = [1, c]
    for _ in range(2, n + 1):
        z.append(2 * c * z[-1] - z[-2])
    return z


def witness(T, c):
    """Strict proper-time realization. Check all distinct-clock time pairs."""
    q = cheb(c, 2 * T)
    E = (c - 1) / (q[T] * q[T - 1])
    U = (c - 1) / c
    margin = 3 * E - F(3, 2) * E**2 - U
    need(margin > 0)
    e = E - margin / 6
    gaps = (e, 3 * e - F(3, 2) * e**2)
    need(0 < e < E and U < gaps[1])
    # Both directions are symmetric for these common-tangent geodesics.
    near = []
    for i in range(-T, T + 1):
        for j in range(i, T + 1):
            for d, gap in enumerate(gaps, 1):
                score = q[j - i] - 1 - gap * q[abs(i)] * q[abs(j)]
                need(score != 0 and (score > 0) == (j - i >= d))
                near.append(abs(score))
    return {
        "centre_leaf_deficit": float(e),
        "leaf_leaf_deficit": float(gaps[1]),
        "least_absolute_inner_product_margin": float(min(near)),
    }


def bound(T):
    need(T in (4, 7, 32))
    x = sp.Symbol("x")
    # c=1+x. Use twice the threshold polynomial to avoid division by 2.
    c = 1 + x
    twice = sp.chebyshevt(2 * T - 1, c) + c
    coeffs = [
        int(n) for n in sp.Poly(twice**2 - 6 * c * twice + 6 * c * x, x).all_coeffs()
    ]
    need(all(n > 0 for n in coeffs[:-2]) and max(coeffs[-2:]) < 0)
    c = sp.Rational(9, 8) + x
    upper = sp.chebyshevt(4, c) * sp.chebyshevt(2, c) - 2 * c * (c + 1)
    need(all(n > 0 for n in sp.Poly(upper, x).all_coeffs()))
    den = 10**18

    def sign(i):
        # Homogeneous evaluation at i / den
        a, scale = coeffs[0], 1
        for v in coeffs[1:]:
            scale *= den
            a = a * i + v * scale
        return a

    lo, hi = 0, den // 8
    need(sign(lo) < 0 < sign(hi))
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sign(mid) < 0:
            lo = mid
        else:
            hi = mid
    need(sign(lo) < 0 < sign(hi))
    with mp.workdps(60):
        hh = [mp.nstr(mp.acosh(1 + mp.mpf(y) / den), 18) for y in (lo, hi)]
    return {
        "half_window": T,
        "positive_root_count": 1,
        "cosh_minus_one_strict_bracket": [str(F(y, den)) for y in (lo, hi)],
        "h_at_bracket_approx": hh,
        "realization_at_lower_end": witness(T, 1 + F(lo, den)),
    }


def volume(pairs):
    # H*tick < 1/25 since cosh(1/25)>1+1/1250.
    high = F(bound(32)["cosh_minus_one_strict_bracket"][1])
    need(high < F(1, 1250))
    t = F(2, 25) ** 2
    low = 16 * (1 - t) / (1 + t) ** 4
    need(pairs == [[17, 76], [17, 76]])
    ratio = F(76, 17)
    need(low > ratio)
    return {
        "minimum_ratio_strict": str(low),
        "minimum_fractional_count_error_strict": str((low - ratio) / (low + ratio)),
    }


def bracketing_laws(T, h):
    """Floating reference for the inequality sign away from the boundary."""
    c = mp.cosh(h)
    A = mp.cosh(T * h) * mp.cosh((T - 1) * h)
    return 2 * A**2 - 6 * c * A + 3 * c * (c - 1)
