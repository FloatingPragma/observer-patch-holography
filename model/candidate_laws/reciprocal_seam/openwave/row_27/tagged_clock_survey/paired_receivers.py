"""Bound the two proper-frequency readings from a common finite Schwarzschild ray."""

from fractions import Fraction as Q
from math import isqrt


def sqrt_bounds(x, scale=10**12):
    lower = isqrt(x.numerator * scale**2 // x.denominator)
    return Q(lower, scale), Q(lower + 1, scale)


def azimuth_bounds(impact, mass, panels=2048):
    """Monotone Riemann sums for the angular separation of the endpoints."""
    left, right = Q(1, 10), Q(1, 6)
    dx = (right - left) / panels
    assert 3 * mass * right < 1
    low_sum, high_sum = Q(0), Q(0)
    for i in range(panels + 1):
        x = left + i * dx
        denom = 1 - impact**2 * x**2 * (1 - 2 * mass * x)
        assert denom > 0
        lo, hi = sqrt_bounds(impact**2 / denom)
        if i < panels:
            low_sum += lo
        if i:
            high_sum += hi
    return low_sum * dx, high_sum * dx


def deflection_bounds(low_impact, high_impact):
    ref_sine = Q(1, 3)
    ref_cos_low, ref_cos_high = sqrt_bounds(1 - ref_sine**2)
    lapse_low, lapse_high = sqrt_bounds(Q(5, 6))
    lower_sine = low_impact * lapse_low / 6
    upper_sine = high_impact * lapse_high / 6
    low_cos = sqrt_bounds(1 - upper_sine**2)[0]
    high_cos = sqrt_bounds(1 - lower_sine**2)[1]
    return (
        lower_sine * ref_cos_low - ref_sine * high_cos,
        upper_sine * ref_cos_high - ref_sine * low_cos,
    )


def check():
    target = azimuth_bounds(Q(2), Q(0))
    impact = Q(20102, 10000), Q(20104, 10000)
    assert azimuth_bounds(impact[0], Q(1, 2))[1] < target[0]
    assert azimuth_bounds(impact[1], Q(1, 2))[0] > target[1]
    s_lo, s_hi = deflection_bounds(*impact)
    assert Q(-291, 10000) < s_lo < s_hi < Q(-289, 10000)
    r_lo, r_hi = sqrt_bounds(Q(27, 25))
    speed = Q(3, 5)
    plus = r_lo * (1 - speed * s_hi), r_hi * (1 - speed * s_lo)
    minus = r_lo * (1 + speed * s_lo), r_hi * (1 + speed * s_hi)
    assert Q(10572, 10000) < plus[0] < plus[1] < Q(10574, 10000)
    assert Q(10210, 10000) < minus[0] < minus[1] < Q(10213, 10000)
    # Only one of the two readings leaves a continuum of possible redshift/bearing pairs.
    for shift, sine in [(Q(24, 25), Q(1, 6)), (Q(108, 125), 0), (1, Q(17, 75))]:
        assert shift * (1 - speed * sine) == Q(108, 125)
    assert (
        len(
            {
                shift * (1 + speed * sine)
                for shift, sine in [
                    (Q(24, 25), Q(1, 6)),
                    (Q(108, 125), 0),
                    (1, Q(17, 75)),
                ]
            }
        )
        == 3
    )
    return (plus, minus)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The verifier uses assertions.")
    for direction, bounds in zip(("+", "-"), check(), strict=True):
        print(direction, *(float(x) for x in bounds))
