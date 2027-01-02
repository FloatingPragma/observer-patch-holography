"""Independent ray quadrature and sign controls for LIGHT_BANDS.md."""

from math import isclose, log, sqrt
from pathlib import Path
from runpy import run_path

integrate = run_path(str(Path(__file__).with_name("mean_field.py")))["integrate"]


def measure(R, p, profile, positive):
    """Read launch angle directly. Use y to remove the singularity at tangency."""
    f, n, a, k, U = profile
    u, v = sqrt(1 - p * p), sqrt(4 - p * p)
    q = 3 * p * (u - u * u / v) / 22
    c = ((4 - 1.5 * p * p) / v - 2 * u) / p - q * (4 * log(2) - 2)
    assert c > 0

    def ray(y):
        s = sqrt(y * y + p * p)
        if y == 0:
            assert p == 1
            return (R * R * a(R) - R * f(R)) / 2
        return p / s**2 * (R * (n(R * s) - n(R)) * s * s / (y * y) - R * f(R * s) / 2)

    echo = 2 * integrate(lambda r: n(R) - n(r) - f(r) / 2, R, 2 * R)
    direct = integrate(ray, u, v) - q * echo

    def kernels(y):
        s = sqrt(y * y + p * p)
        G = (
            p * (y - u) / 2
            - p * (s * s - 1) / (2 * v)
            + q * (2 * (s * s - 1) - (s**3 - 1) / 3)
        )
        a_y = (p**3 * (1 - y / v) + 4 * q / 3 * (8 - s**3) * y) / s**5
        b_y = 2 * G * y / s**4
        if positive:
            assert min(a_y, b_y) >= -1e-14
        return a_y, b_y, s

    def predicted(y):
        alpha, beta, s = kernels(y)
        return alpha * k(R * s) + beta * R * U(R * s)

    test = integrate(predicted, u, v)
    assert isclose(test, direct, abs_tol=2e-9)
    assert isclose(3 * integrate(lambda y: kernels(y)[0], u, v), c, abs_tol=2e-10)
    if positive:
        assert k(R) / 3 - 1e-9 <= direct / c <= k(2 * R) / 3 + 1e-9
    return direct / c


def smooth(M, lam, d, h):
    # U=d*r^4 and V=h*r^4 independently of the two integration constants.
    c = (h - 4 * d) / 5

    def f(r):
        return -2 * M / r - lam * r * r + c * r**4

    def n(r):
        return f(r) / 2 + d * r**4 / 4

    def a(r):
        return M / r**2 - lam * r + (2 * c + d) * r**3

    def k(r):
        return 3 * M + (d + h) * r**5 / 5

    def U(r):
        return d * r**4

    return f, n, a, k, U


def conformal():
    # Compact change in 1<r<2 with four zero derivatives at both ends.
    def base(r):
        return max(0, (r - 1) * (2 - r))

    def n(r):
        return base(r) ** 5

    def a(r):
        return 5 * base(r) ** 4 * (3 - 2 * r)

    def f(r):
        return 2 * r * a(r)

    def k(r):
        return -r * r * a(r)

    def U(r):
        return -r * r * (20 * base(r) ** 3 * (3 - 2 * r) ** 2 - 10 * base(r) ** 4)

    return f, n, a, k, U


def check():
    angles = (0.2, 0.5, 1 / sqrt(2), 0.95, 1.0)
    for lam in (-0.2, 0.0, 0.125):
        for d, h in ((0, 0), (0.01, 0), (0, 0.01), (0.02, 0.01)):
            profile = smooth(0.25, lam, d, h)
            x, y = [[measure(R, p, profile, True) for p in angles] for R in (1.0, 2.0)]
            if d + h:
                assert max(x) < min(y)
            else:
                assert all(abs(z - 0.25) < 1e-8 for z in x + y)
                a = profile[2]
                for r in (1.0, 1.5, 2.0):
                    assert isclose(r * r * (8 * a(r) - 4 * a(2 * r)) / 7, 0.25)
    altered = conformal()
    assert altered[2](1.25) > 0
    for p in angles:
        assert abs(measure(1.0, p, altered, False)) < 1e-9
    print(
        "Two bands and five launch angles. The sign-free control hides a changed release."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
