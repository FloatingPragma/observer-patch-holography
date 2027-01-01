"""Check the band test under moving markers and unknown drift of the length unit."""

from fractions import Fraction as F
from itertools import pairwise, product
from math import asin, isclose, sqrt


def integral(k, a, b):
    return F(b ** (k + 1) - a ** (k + 1), k + 1)


def bump(a, b):
    # Integral of 30(x-a)^2(b-x)^2/(b-a)^5 on one cell.
    coeff = [
        a * a * b * b,
        -2 * a * b * (a + b),
        a * a + 4 * a * b + b * b,
        -2 * (a + b),
        1,
    ]
    return 30 * sum(c * integral(k, a, b) for k, c in enumerate(coeff)) / (b - a) ** 5


def survey(t, alpha, shift, source):
    # Reference X=ds/dR=1+tR^2. Initial inner radius 1.
    def weight(r):
        return r**2 * (1 + t * r * r)

    def volume(r):
        return integral(2, 0, r) + t * integral(4, 0, r)

    def core_derivative(r):
        # The active transfer adds one integrated unit below 1, removes it
        # between 1 and 2. Other bands and the full volume are unchanged.
        return source * (5 * integral(4, 0, 1) - int(r >= 2) * bump(1, 2))

    markers = {}
    for x in range(1, 6):
        # Physical marker motion. Inner anchor has zero *relative* motion.
        move = x * alpha + shift * (x - 1) ** 2
        dvolume = core_derivative(x) + weight(x) * move
        markers[x] = volume(x), dvolume - 3 * alpha * volume(x), move - x * alpha
    return markers


def infer(t, markers):
    # No knowledge of alpha, shift or source. Only shell volume differences
    # and relative movements are used.
    k, u = [], []
    for a, b in pairwise(markers):

        def endpoints(r):
            vol, dvol, dr = markers[r]
            x = 1 + t * r * r
            return 3 * vol - r**3 * x, dvol - r * r * x * dr

        ka, ua = endpoints(a)
        kb, ub = endpoints(b)
        k.append(kb - ka)
        u.append(ub - ua)
        assert k[-1] == -2 * t * integral(4, a, b)
    recovered = -u[1] / k[1] if k[1] else None
    if recovered is None:
        assert not any(k)
    else:
        assert all(u[i] + recovered * k[i] == 0 for i in (2, 3))
    return recovered, u[0] + (recovered or 0) * k[0]


def de_sitter():
    # R in units of the de Sitter radius. Integrate exactly in asin R.
    for grid in ((0.10, 0.21, 0.35, 0.46, 0.53), (0.34, 0.57, 0.81, 0.92, 0.99)):
        ratios = []
        for a, b in pairwise(grid):

            def f(r):
                return sqrt(1 - r * r)

            def vol(r):
                return (asin(r) - r * f(r)) / 2

            def tide(r):
                # Integral of r^4 (1-r^2)^(-3/2).
                return r / f(r) - 1.5 * asin(r) + r * f(r) / 2

            k = 3 * (vol(b) - vol(a)) - b**3 / f(b) + a**3 / f(a)
            assert k < 0 and isclose(k, tide(a) - tide(b), abs_tol=2e-14)
            length = 1 / f(b) - 1 / f(a)
            ratios.append(-k / length)
            assert a**3 < ratios[-1] < b**3

        def residual(data):
            slope = (data[2] - data[1]) / (ratios[2] - ratios[1])
            return [data[i] - data[1] - slope * (ratios[i] - ratios[1]) for i in (0, 3)]

        for mass, drift, signal in product((-2, 0, 3), (-1, 0, 2), (-1, 0, 1)):
            panel = [mass + drift * ratio for ratio in ratios]
            panel[0] += signal
            inner, held = residual(panel)
            assert abs(inner - signal) < 1e-12 and abs(held) < 1e-12
            panel[3] += 0.125
            assert abs(residual(panel)[1] - 0.125) < 1e-12


def main():
    cases = 0
    for t, alpha, shift, source in product(
        (F(-1, 50), F(0), F(1, 16)), (F(-3, 2), F(0), F(1, 7)), (-2, 0, 4), (-1, 0, 1)
    ):
        table = survey(t, alpha, shift, source)
        rate, inner = infer(t, table)
        assert rate == (alpha if t else None)
        assert inner == -source
        cases += 1
    de_sitter()
    print(cases, "rational moving-marker checks, two curved grids with 54 held tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
