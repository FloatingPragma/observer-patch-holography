"""Analytic native-independent controls. All reported enclosures use rational arithmetic."""
from fractions import Fraction as F
from math import isqrt


def log_bounds(d):
    """ln d = 2 atanh((d-1)/(d+1)); geometric remainder bound."""
    q = F(d - 1, d + 1)
    n = 30
    lo = 2 * sum(q ** (2*i + 1) / (2*i + 1) for i in range(n))
    return lo, lo + 2*q**(2*n + 1) / ((2*n + 1)*(1-q*q))


def sqrt_bounds(lo, hi):
    den = 10**12
    def floor_scaled(x):
        return isqrt((x.numerator * den**2) // x.denominator)
    return F(floor_scaled(lo), den), F(floor_scaled(hi) + 1, den)


def area_from_ray(length, theta, sin_min, mismatch=F(0)):
    low = max(F(0), (length[0] - mismatch)/theta[1])
    high = length[1]/(theta[0]*sin_min)
    assert low <= high
    return low**2, high**2


def controls(d, offset=F(0)):
    """Flat outer collar. R² = 1 + ln(d)/100 + optional adversarial offset."""
    lo, hi = log_bounds(d)
    r2 = (1+lo/100+offset, 1+hi/100+offset)
    low, high = sqrt_bounds(*r2)
    # Radial proper stretch h in 1/4 < r < 3/4 exactly restores V/4π=1/3.
    core = F(3,4)**3-F(1,4)**3
    assert 1 + (1-high**3)/core > 0
    half = F(1,100)
    # The chord stays outside 3/4. The outer collar excludes faster core detours.
    cos_min = 1-half**2/2
    assert low*cos_min > F(3,4)
    assert 2*(low-F(3,4)) > 2*high*half
    # Chord light length = 2 R sin(θ/2), local sin α = cos(θ/2).
    sin_lo = half-half**3/6
    sin_hi = sin_lo+half**5/120
    measured = area_from_ray((2*low*sin_lo, 2*high*sin_hi),
                             (2*half, 2*half), cos_min)
    assert measured[0] <= r2[0] <= r2[1] <= measured[1]
    return measured


def diff(a, b):
    return a[0]-b[1], a[1]-b[0]


def residual(d3, d2, k):
    assert d2[0] > 0
    return d3[0]-k[1]*d2[1], d3[1]-k[0]*d2[0]


def show(label, x):
    print(f"{label}: [{float(x[0]):.9g}, {float(x[1]):.9g}]")


def main():
    # Distinct masks 9, 4, 9+6, 9+4, 4+6, in the order used by the survey.
    r9, r4, r96, r94, r46 = [controls(d) for d in (1, 3, 2, 1, 1)]
    d3, d2, tie = diff(r4, r9), diff(r96, r94), diff(r94, r46)
    l3, u3 = log_bounds(3)
    l2, u2 = log_bounds(2)
    k = l3/u2, u3/l2
    held = residual(d3, d2, k)
    show("area difference at d=3", d3)
    show("area difference at d=2", d2)
    show("held no-gain residual", held)
    show("held tie", tie)
    assert d3[0] > d2[1] > d2[0] > 0
    assert held[0] <= 0 <= held[1] and tie[0] <= 0 <= tie[1]

    # Keep both training differences fixed and perturb only the tied arm.
    broken = diff(r94, controls(1, F(2,1000)))
    show("perturbed tie", broken)
    assert broken[1] < 0

    # On a round optical 3-sphere a great circle along an equatorial shell
    # supplies both the shortest arc and a long return. θ=π/4 in both.
    # After dividing lengths and angles by π the inferred radii are 1 and 7.
    assert area_from_ray((F(1,4),)*2,(F(1,4),)*2,F(1)) == (1,1)
    assert area_from_ray((F(7,4),)*2,(F(1,4),)*2,F(1)) == (49,49)
    print("non-first return on the same shell: inferred area / true area = 49")


if __name__ == "__main__":
    main()
