"""Cross-check the signed finite-band observable and its radial interpretation."""

from math import cos, isclose, log, pi, sin

from scipy.integrate import quad

LOG2 = log(2)


def sinc(x):
    return 1 if x == 0 else sin(x) / x


def weight(t):
    return 3 * t / 16 if t <= 2 else 1 / t - t / 16


def window(response, a):
    """Average a dimensionless signed response. Its argument is squared transfer."""
    return quad(lambda t: weight(t) * response((a * t) ** 2), 0, 4,
                points=[2], epsabs=2e-13)[0] / LOG2


def radial_weight(x):
    return window(lambda s: sinc(s ** 0.5 * x), 1)


def radial_derivative(x):
    if x == 0:
        return 0.0

    def integrand(t):
        z = t * x
        return weight(t) * t * (cos(z) - sinc(z)) / z
    return quad(integrand, 0, 4, points=[2])[0] / LOG2


def response(shells, s):
    return sum(charge * sinc(s ** 0.5 * radius) for radius, charge in shells)


def electrode_weight(inner, outer, r):
    """Angular-mean potential difference in units of a central unit charge."""
    return ((1 / max(inner, r) - 1 / max(outer, r))
            / (1 / inner - 1 / outer))


def check():
    for power, exact in [(0, 1), (2, 3 / LOG2), (4, 20 / LOG2)]:
        assert isclose(window(lambda s: s ** (power / 2), 1), exact)
    for x in [0, 0.05, 0.5, 1.75, pi, 5, 9]:
        assert isclose(radial_derivative(x), -x * sinc(x) ** 4 / LOG2, abs_tol=2e-12)
        via_slope = 1 - quad(lambda u: u * sinc(u) ** 4, 0, x)[0] / LOG2
        assert isclose(radial_weight(x), via_slope, abs_tol=2e-12)

    # Same nonzero sampled scattering signal and signed second moment, but
    # opposite signs in the first occupied radial bin. Radii in units of R.
    base = [(2.5, 1), (3, -1)]
    additions = [(1, 5), (2, -8), (3, 3)]
    alternatives = [base + [(r, sign * q / 4) for r, q in additions] for sign in [1, -1]]
    for shells in alternatives:
        assert sum(q for r, q in shells) == 0
        moment = sum(q * r**2 for r, q in shells)
        assert moment == -11 / 4
        for j in range(1, 21):
            s = (j * pi) ** 2
            assert isclose(response(shells, s), response(base, s), abs_tol=1e-14)
        assert isclose(response(shells, pi**2), 2 / (5 * pi))
        b4 = sum(abs(q) * r**4 for r, q in shells)
        a = 0.9 * (12 * abs(moment) / (5 * b4)) ** 0.5
        inner = window(lambda s: response(shells, s), a)
        broad = window(lambda s: response(shells, s), a / 2)
        error_bound = 5 * a**4 * b4 / (32 * LOG2)
        assert abs(inner - broad + 3 * a**2 * moment / (8 * LOG2)) <= error_bound
        assert inner > broad > 0
        assert sum(q * electrode_weight(4, 5, r) for r, q in shells) == 0
    assert alternatives[0][2][1] > 0 > alternatives[1][2][1]
    print("Window normalization, slope, moments, two-scale signs, and opposite-centre controls pass.")


if __name__ == "__main__":
    check()
