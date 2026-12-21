"""An integer lower bound for the angular report of a nearest-home detector.

Axes are the opening bisector, the difference of its bearings and their
normal.  On each latitude t in (0,1], average over a uniform longitude.
"""

from math import comb, isqrt
from fractions import Fraction
import json
from pathlib import Path

D = 10**6
R, S, C = 934172, 356822, 577350
V = [(0, R, S), (S, 0, R), (C, C, C), (R, S, 0)]


def coordinates():
    # Lower entries are scaled by D. The next integer is an upper bound.
    assert (
        0 < (6 * R**2 - 3 * D**2) ** 2 < 5 * D**4 < (6 * (R + 1) ** 2 - 3 * D**2) ** 2
    )
    assert 6 * R**2 > 3 * D**2
    assert (
        0 < (3 * D**2 - 6 * (S + 1) ** 2) ** 2 < 5 * D**4 < (3 * D**2 - 6 * S**2) ** 2
    )
    assert 3 * D**2 > 6 * (S + 1) ** 2
    assert 3 * C**2 < D**2 < 3 * (C + 1) ** 2
    assert 0 < S < C < R < D


def sector(j, m):
    # u = tan(longitude/2) in [j/m,(j+1)/m], positive octant.
    def cos(k):
        return D * (m * m - k * k) // (m * m + k * k)

    def sin(k):
        return D * 2 * m * k // (m * m + k * k)

    # 4/pi > 14/11. Use the lower measure in each sector.
    weight = Fraction(14 * m, 11 * (m * m + (j + 1) ** 2))
    return cos(j + 1), cos(j) + 1, sin(j), sin(j + 1) + 1, weight


def audit(n=96, m=256):
    coordinates()
    sectors = [sector(j, m) for j in range(m)]
    bounds = []
    averages = []
    for i in range(n):
        # At t=i/n, multiply each dot product by n*D**3.
        radius = isqrt((n * n - i * i) * D * D)
        axial = i * D * D
        total = Fraction()
        for x, X, y, Y, w in sectors:
            best = max(a * axial + radius * (b * x + c * y) for a, b, c in V)
            least = next(
                a
                for a, b, c in V
                if (a + 1) * axial + (radius + 1) * ((b + 1) * X + (c + 1) * Y) >= best
            )
            total += w * least
        # The maximizing axial component is nondecreasing in t. At
        # i=0 take the positive-side limit so negative sites drop out.
        ratio = total * n / ((i + 1) * D)
        bounds.append(ratio)
        averages.append(total / D)
    lower = min(bounds)
    assert lower > Fraction(4, 5)
    # Compare lower step function for F with upper step function for t.
    # For caps ending inside an interval the difference is affine in the cutoff.
    caps = [
        sum(averages[i:]) / Fraction(n * (n + 1) - i * (i + 1), 2 * n) for i in range(n)
    ]
    cap = min(caps)
    assert cap > Fraction(9, 10)
    # At K=1, asin(r)=pi/2-asin(s), r*s=1/3. Bound the positive series
    # for asin(s) from above using a geometric tail and pi > 3.141592.
    u = Fraction(S + 1, D)
    series = sum(
        Fraction(comb(2 * i, i), 4**i * (2 * i + 1)) * u ** (2 * i + 1)
        for i in range(12)
    )
    upper = series + u**25 / (1 - u * u)
    harmonic = (1 - 2 * (upper + Fraction(1, 3)) / Fraction(3141592, D)) / Fraction(
        R + 1, D
    ) ** 2
    assert harmonic > Fraction(63656, 100000)
    reported = cap * harmonic
    return dict(
        latitude_intervals=n,
        longitude_intervals=m,
        least_interval=bounds.index(lower),
        certified_floor_millionths=lower.numerator * D // lower.denominator,
        least_cap_interval=caps.index(cap),
        cap_floor_millionths=cap.numerator * D // cap.denominator,
        harmonic_floor_millionths=harmonic.numerator * D // harmonic.denominator,
        reported_floor_millionths=reported.numerator * D // reported.denominator,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = audit()
    receipt = Path(__file__).with_suffix(".json")
    if receipt.exists():
        assert json.loads(receipt.read_text()) == result
    print(json.dumps(result, indent=2))
