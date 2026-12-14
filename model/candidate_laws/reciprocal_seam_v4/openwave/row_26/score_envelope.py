"""Finite clock ranges for the two-dimensional score comparison."""

from fractions import Fraction
from math import inf, nextafter


def upper_bounds() -> tuple[float, float]:
    """Bound |1 − exp(−iaQ)[0,0]|²/30 for Q = [[7,1],[1,6]].

    The two ranges start at zero and end at 2π/q₊ and 2π respectively,
    with q± = (13 ± √5)/2. Since q₊ > 7.6 and π < 22/7, it suffices
    to cover through 5/6 and 44/7 on the grid of spacing 1/N.

    Propagate the first column by the degree-five Taylor polynomial.
    Its operator error per step is at most (8/N)^6 / 720 < 8e−20 by
    the integral remainder and unitarity. Compute the polynomial exactly,
    then floor its four real components in units of 1e−18, adding at
    most 2e−18 in norm. While the column has norm below two, unitarity
    bounds new error by old error plus 3e−18. Fewer than 26000 steps
    thus keep the error below 1e−13 and the norm below two by induction.
    The resulting probability error is below 1e−12 by difference of squares.

    The diagonal amplitude has weights w± = (1 ± 1/√5)/2 on q±.
    Thus 30|p″| ≤ 2(Q²)[0,0] + 2w₊w₋(q₊−q₋)² = 102.
    Linear interpolation costs at most 17/(40 N²). Add both errors
    as rationals and round each binary64 result upward by one step.
    """
    n, scale = 4096, 10**18
    denominator = 120 * n**5
    stops = ((5 * n + 5) // 6, (44 * n + 6) // 7)
    margin = Fraction(1, 10**12) + Fraction(17, 40 * n**2)
    a, b, c, d = scale, 0, 0, 0  # column (a + ic, b + id) / scale
    peak = 0
    bounds = []
    for j in range(1, stops[1] + 1):
        u, v, x, y = a, b, c, d
        weight = denominator
        a, b, c, d = weight * u, weight * v, weight * x, weight * y
        for k in range(1, 6):
            u, v, x, y = 7 * x + y, x + 6 * y, -7 * u - v, -u - 6 * v
            weight //= n * k  # 5! N^5 / (k! N^k)
            a += weight * u
            b += weight * v
            c += weight * x
            d += weight * y
        a, b, c, d = (z // denominator for z in (a, b, c, d))
        peak = max(peak, (scale - a) ** 2 + c**2)
        if j in stops:
            upper = Fraction(peak, 30 * scale**2) + margin
            bounds.append(nextafter(float(upper), inf))
    return bounds[0], bounds[1]
