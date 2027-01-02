"""Synthetic checks for the angular-mean implication in MEAN_FIELD.md."""

from fractions import Fraction as F
from math import asin, fsum, log, pi, sqrt


def integral(poly, lo, hi, power):
    # Exact rational Laurent integrals used below have no logarithmic term.
    total = F(0)
    for j, a in poly.items():
        if a:
            n = j + power + 1
            assert n and (lo or n > 0)
            total += a * (hi**n - lo**n) / n
    return total


def collar(b, d):
    """Integrate g and P exactly on both sides of the peak."""
    assert b > 2 * d > 0
    L = d * d / (2 * b)
    c = b * b - d * d
    S = (c * c, 4 * c * d, 4 * d * d - 2 * c, -4 * d, 1)
    last = F(0)
    mass = F(0)
    fifth = F(0)
    flat = integral({0: L}, F(0), b - d, 2)
    quad = integral({0: L}, F(0), b - d, 4)
    for lo, hi, inside in ((b - d, b, True), (b, b + d, False)):
        g = {j - 1: -a / (16 * b * d) for j, a in enumerate(S)}
        if inside:
            g[0] += b / 2
            g[2] -= 1 / (2 * b)
        flat += integral(g, lo, hi, 2)
        quad += integral(g, lo, hi, 4)
        P = {j + 3: -j * a / (j + 3) for j, a in g.items()}
        P[0] = last - sum(a * lo**i for i, a in P.items())
        last = sum(a * hi**i for i, a in P.items())
        assert last > 0 if inside else last == 0
        mass += integral(P, lo, hi, -4)
        fifth += integral(P, lo, hi, 1)
    assert flat == 0 and quad == -d * d * b**4 / 15
    assert 3 * mass == L and 3 * fifth == L * b**5
    # U=u r^4, V=v r^4, k=3M+(u+v)r^5/5. The constant mass
    # component is supported inside the inner rim and contributes L M.
    T = 3 * b
    for u, v in [(0, 0), (0, 1), (1, 0), (2, 5)]:
        M = F(7)
        area = L * M - (v - 4 * u) * quad / 2
        assert area == 3 * M * mass + (v - 4 * u) * fifth / 5
        delta = 3 * M + (u + v) * T**5 / 5 - 3 * area / L
        assert delta == (u + v) * (T**5 - b**5) / 5 + u * b**5
        assert delta >= 0 and (delta == 0) == (u == v == 0)


def integrate(fn, lo, hi):
    n = 1024
    step = (hi - lo) / n
    return (
        step
        / 3
        * fsum(
            (1 if i in (0, n) else 4 if i % 2 else 2) * fn(lo + i * step)
            for i in range(n + 1)
        )
    )


def compare(R, b, M, lam, u, v):
    # The same smooth first variations as in the collar check.
    T = 2 * R
    c = (v - 4 * u) / 5
    m = M + c * b**5 / 3
    delta = 3 * M + (u + v) * T**5 / 5 - 3 * m

    def f(r):
        return -2 * M / r - lam * r * r + c * r**4

    def n(r):
        return f(r) / 2 + u * r**4 / 4 + 1.25

    def a(r):
        return M / r**2 - lam * r + (2 * c + u) * r**3

    uniform = (-f(T) - 2 * m / T) / T**2
    tol = 1e-10
    for i in range(41):
        r = R * (1 + i / 40)
        assert abs(f(r) + 2 * m / r + uniform * r * r) <= 2 * delta / r + tol
        assert abs(a(r) - m / r**2 + uniform * r) <= 2 * delta / r**2 + tol
        assert (
            abs(n(r) - n(R) - m * (1 / R - 1 / r) + uniform * (r * r - R * R) / 2)
            <= 2 * delta * (1 / R - 1 / r) + tol
        )
    estimate = R**2 * (8 * a(R) - 4 * a(T)) / 7 - m
    assert -17 * delta / 21 - tol <= estimate <= 31 * delta / 21 + tol
    p = R / sqrt(2)

    def bearing(r):
        w = 1 - p * p / r**2
        return p / (r * r * sqrt(w)) * ((n(r) - n(R)) / w - f(r) / 2)

    C = integrate(bearing, R, T)
    E = 2 * integrate(lambda r: n(R) - n(r) - f(r) / 2, R, T)
    w = 1 - 1 / sqrt(7)
    q = 3 * w / 44
    ecoef = 4 * log(2) - 2
    ccoef = 13 / (2 * sqrt(7)) - 2
    bound = w + pi / 4 - asin(1 / sqrt(8))
    assert abs(C - ccoef * m / R - w * uniform * R * R / 4) <= bound * delta / R + tol
    assert (
        abs(E - ecoef * m - 11 * uniform * R**3 / 3) <= (4 - 2 * log(2)) * delta + tol
    )
    residual = R * C - q * E - (ccoef - q * ecoef) * m
    assert -tol <= residual <= (ccoef - q * ecoef) * delta / 3 + tol
    return ccoef - q * ecoef


def controls():
    # Unit R, T=2, collar strictly below R. Perturb only outside it.
    # Each example has M_A=k(T)=0. Integrate z inward with z(T)=0.
    def bump(r):
        if r <= 1 or r >= 2:
            return 0.0
        from math import exp

        return exp(4 - 1 / ((r - 1) * (2 - r)))

    for radial in (False, True):

        def values(r):
            return (0.0, -bump(r)) if radial else (bump(r), 0.0)

        def derivative(r):
            k, U = values(r)
            return -2 * (k - r * U) / r**4

        # Inside the band the inferred M from two release slopes is nonzero.
        def release(r):
            k, _ = values(r)
            return k / r**2 + r * integrate(derivative, r, 2.0)

        assert values(2) == (0, 0)
        assert abs(8 * release(1) - 4 * release(2)) > 0.01


def check():
    assert 13 < sqrt(147) + sqrt(3) < 14
    for b, d in ((14, 2), (5, 1), (9, 4)):
        collar(F(b), F(d))
    controls()
    for R in (17, 25):
        for lam in (-0.0004, 0, 0.0007):
            for u, v in ((0, 0), (1, 0), (0, 1), (1, 4), (2, 3)):
                coeff = compare(R, 14, 0.125, lam, u * 1e-9, v * 1e-9)
    print("Synthetic mean release, echo and bearing checks. Joint coefficient", coeff)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
