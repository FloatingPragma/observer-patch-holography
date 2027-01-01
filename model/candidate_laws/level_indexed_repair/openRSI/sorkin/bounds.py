"""Rational certificates for the geometry and analytic estimates in PULSES.md."""

from fractions import Fraction as Q
from itertools import product


def main():
    r, m = Q(1, 32), Q(1, 20)
    f, g, h, k, w = (0, 0), (1, 0), (2, 0), (2, 8), (5, 6)
    lo, hi, space = Q(52, 1000), Q(54, 1000), Q(5, 1000)
    assert lo**2 - space**2 > m**2 > 4 * Q(1, 50) ** 2 and lo < hi

    def future(src, dst, extra=0):
        return dst[0] - src[0] - abs(dst[1] - src[1]) > 4 * r + 2 * extra

    for a, b in ((f, g), (g, h), (f, h), (k, w)):
        assert future(a, b)
    for a, b in product((f, g, h), (k, w)):
        assert abs(b[1] - a[1]) - abs(b[0] - a[0]) > 4 * r
    gap = w[1] - h[1] - (w[0] - h[0]) - 4 * r
    assert gap == 3 - 4 * r > 0

    # Gaussian amplitude. The Green function is at least 1/4 inside each
    # cone up to this age by the angular average.
    large, eps = 8, Q(1, 8)
    age = w[0] + large - h[0] + 2 * r
    assert 1 - (m * age) ** 2 / 4 >= Q(1, 2)
    assert 2 * large * (hi + space) < 1
    assert future(h, (w[0] + 2, w[1] - 2), eps)
    assert future(k, w, eps)
    assert (2 + eps) ** 2 + eps**2 < 5
    # Two areas, phase, fields and Gaussian normalizations. Use 2*pi < 7,
    # sigma <= 1 and e > 2.
    main_term = (2 * eps) ** 4 * Q(1, 2) * Q(1, 4) ** 2 / 7**2
    tail = Q(8, 4) / 2 ** (large**2 // 2 - 5)
    assert main_term - tail > Q(1, 10**6)

    # For the midpoint pairing, both times are bounded by retarded
    # support and the midpoint. Bound both spatial displacements too.
    first = h[0] - r
    last = 2 * (w[0] + r) - first
    span = last - first
    dx = k[1] - h[1] + 2 * (span + r)
    assert span < 7 and dx < 22 and span < age
    assert 7 * hi + 22 * space < 1
    radius = Q(1, 16)
    assert future(h, (w[0], w[1] - 4), radius / 2)
    assert future(k, (w[0], w[1] + 4), radius / 2)
    cross = (2 * radius) ** 2 * Q(1, 2) * Q(1, 4) ** 2
    auto = Q(14 * 44, 4)
    assert cross == Q(1, 2048) and auto == 154
    delta = cross / auto
    negative = -2 * delta * cross + delta**2 * auto
    assert negative == -Q(1, 2048**2 * 154) < 0
    # Compact pulses. Opposite signs in the two momenta bins even after
    # conditioning on a click. The second channel lies strictly above
    # the auxiliary pair threshold.
    low2, high2 = Q(49, 100), Q(51, 100)
    left2, right2 = Q(39, 100), Q(40, 100)
    assert low2**2 - right2**2 > m**2
    assert hi * (2 * r) + space * (8 + 2 * r) < 1
    phase_min = left2 * (8 - 2 * r) - high2 * 2 * r
    phase_max = right2 * (8 + 2 * r) + high2 * 2 * r
    assert 3 < phase_min < phase_max < Q(33, 10)
    assert (high2 + right2) * (2 * r) < 1
    print("Second channel phase magnitude between", phase_min, "and", phase_max)
    print("Gaussian lower prefactor >", main_term - tail, "> 1/1000000")
    print("Gaussian upper exponent numerator", gap**2 / 4)
    print("Midpoint cross >=", cross, "auto <=", auto)
    print("Midpoint source control, delta", delta, "upper bound", negative)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
