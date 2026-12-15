"""One volume, one outer bearing and a weighted return. Synthetic geometry checks."""

from cmath import sqrt as root
from math import sqrt

import pytest
from scipy.integrate import quad

u, v = 0.25, 0.5


def integrate(f, end=v):
    return quad(f, u, end, epsabs=1e-13)[0]


def q(r):
    return sqrt(1 - r**2)


def s(r):
    return sqrt(1 - 2 * r**2)


def p(r):
    return q(r) / s(r) * integrate(lambda y: y**4 / (q(y) ** 3 * s(y)), r)


def density(r):
    # A p' with p'=(r^4 + r p)/(q^2 s^2).
    return (r**4 + r * p(r)) / (r**3 * q(r) * s(r) ** 2)


def direct(r, mass, cubic, shift, mode):
    """Differentiate exact static readings by complex step.

    F=1-r²-2t(mass/r+cubic*r²), N=√F exp(t(shift/r+mode/q)).
    No gravity equation or reconstruction from the integrated identity.
    """
    t = 1e-15j
    f = 1 - r**2 - 2 * t * (mass / r + cubic * r**2)
    df = -2 * r - 2 * t * (-mass / r**2 + 2 * cubic * r)
    ddf = -2 - 4 * t * (mass / r**3 + cubic)
    n = -shift / r**2 + mode * r / q(r) ** 3
    dn = 2 * shift / r**3 + mode * (1 + 2 * r**2) / q(r) ** 5
    g = df / 2 + f * t * n
    dg = ddf / 2 + t * (df * n + f * dn)
    # Gauss curvature of -N² dT² + dr²/F and the angular Weyl projection.
    base = -dg - g * t * n
    weyl = ((1 - f) / r**2 + (df / 2 + g) / r + base) / 3
    readings = (r**2 / root(f), -root(f) + r * g / root(f), q(r) ** 2 * weyl, r**2 * g)
    return tuple(x.imag / t.imag for x in readings)


def test_mean_and_controls():
    norm = integrate(density)
    rim = p(v) * q(v) ** 2 / v**2
    volume = 1 / q(v) - 1 / q(u)
    time = integrate(lambda r: p(r) / (r**2 * q(r) ** 3))
    assert (norm, rim, volume, time / norm) == pytest.approx(
        (0.161274073, 0.038615803, 0.121904979, 0.037030533), abs=1e-9
    )
    assert volume / rim == pytest.approx(3.15686763, abs=1e-8)
    assert p(u) == 0

    def survey(*params):
        def read(r, i):
            return direct(r, *params)[i]

        shell = integrate(lambda r: read(r, 0))
        bearing = read(v, 1)
        tail = integrate(lambda r: 3 * p(r) * read(r, 2) / (r * q(r)))
        release = integrate(lambda r: density(r) * read(r, 3))
        assert release == pytest.approx(tail + rim * bearing - shell, abs=1e-12)
        return shell / volume, bearing, tail, release / norm

    # A nonconstant mass profile with an independent lapse.
    survey(0.5, -3, 0.1, -0.25)
    m, angle, z, d = survey(1, 0, 0, 0)
    assert (m, angle, z, d) == pytest.approx((1, 3.849001795, 0.134546756, 1), abs=1e-9)
    assert (z - volume) / norm > 0.078
    # Same mass and outer bearing, zero return slope at every radius.
    k = 2 * (q(v) / v) ** 3
    assert survey(1, 0, 2, k) == pytest.approx((m, angle, 0, 0.165726059), abs=1e-9)
    assert integrate(lambda r: abs(direct(r, 1, 0, 2, k)[2])) < 1e-12
    # Vary only the homogeneous mode. Volume and return do not see it.
    m2, angle2, z2, d2 = survey(1, 0, 2, 0)
    assert (m2, z2) == pytest.approx((m, 0), abs=1e-12)
    assert angle2 < angle and d2 < 0
