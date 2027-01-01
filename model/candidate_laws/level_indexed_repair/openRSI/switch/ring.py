"""Check the local angular construction and the clock term in each band."""

from fractions import Fraction as F
from itertools import pairwise, product
from math import acos, asin, atan, cos, pi, sin, tan


def polygons():
    # On a unit optical sphere project the two neighbouring vertices onto
    # the tangent plane at the observer. Their angle is the interior angle.
    for r in (0.35, 0.7, 1.1):
        previous = 1
        for size in (6, 12, 24, 48):
            step = 2 * pi / size
            side = 2 * asin(sin(r) * sin(step / 2))
            # Unit vectors to the two neighbours projected off the radius.
            along = cos(r) ** 2 + sin(r) ** 2 * cos(step)
            between = cos(r) ** 2 + sin(r) ** 2 * cos(2 * step)
            interior = acos((between - along**2) / (1 - along**2))
            turn = size * (pi - interior) / (2 * pi)
            exact = size * atan(cos(r) * tan(step / 2)) / pi
            assert abs(turn - exact) < 2e-10
            depth = min(side / 2, side**2 / (8 * tan(r - side / 2)))
            error = turn - cos(r)
            assert 0 < error < previous
            assert error <= cos(r - depth) - cos(r)
            previous = error
        print("Optical radius", r, "48 vertices, turn error", previous)


def moment(a, b, k):
    return F(b ** (k + 1) - a ** (k + 1), k + 1)


def bands(xs, k, lapse, optical, offset):
    # ell = 1, n = offset + lapse*z^k, delta C = optical*z^(k+1).
    def rate(z):
        return offset + lapse * z**k

    def beta(z):
        # Independently vary the area and volume in units of 8 pi and 4 pi.
        u = z * rate(z) + optical * z ** (k + 1)
        area = z * u
        volume = 3 * offset * moment(0, z, 2) + (3 * lapse + 2 * optical) * moment(
            0, z, k + 2
        )
        return -area + volume / z

    angular = -(k + 1) * optical
    spatial = angular - k * lapse
    intervals = list(pairwise(xs))
    widths = [b**2 - a**2 for a, b in intervals]
    p = [2 * moment(a, b, 4) / (b**2 - a**2) for a, b in intervals]
    fraction = (p[2] - p[1]) / (p[2] - p[0])
    weights = (fraction, -1, 1 - fraction)
    assert sum(weights) == sum(w * t for w, t in zip(weights, p, strict=True)) == 0
    joint = direct = 0
    for (a, b), width, w in zip(intervals, widths, weights, strict=True):
        angle = angular * moment(a, b, k + 2)
        clock = 3 * (lapse * moment(a, b, k + 2) + offset * moment(a, b, 2))
        prediction = a**3 * rate(a) + angle + clock
        j = prediction - b**3 * rate(b)
        assert j == spatial * moment(a, b, k + 2)
        assert j == b * beta(b) - a * beta(a)
        assert rate(b) - rate(a) == (angular - spatial) * moment(a, b, k - 1)
        if optical == 0 and lapse:
            assert angle == 0 and j
        if spatial == 0:
            assert prediction == b**3 * rate(b)
        joint += 2 * w * j / width
        direct += 2 * w * (b * beta(b) - a * beta(a)) / width
    assert joint == direct
    if k == 2:
        assert joint == 0


def main():
    polygons()
    grids = ((1, 2, 4, 7), (F(1, 3), F(3, 5), F(4, 5), F(7, 4)))
    cases = 0
    for xs, k, offset in product(grids, range(2, 9), (0, -7, F(1, 5))):
        for lapse, optical in ((0, 1), (1, 0), (2, -3), (k + 1, -k)):
            bands(xs, k, lapse, optical, offset)
            cases += 1
    assert cases == 168
    print(cases, "profiles checked in three bands each")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
