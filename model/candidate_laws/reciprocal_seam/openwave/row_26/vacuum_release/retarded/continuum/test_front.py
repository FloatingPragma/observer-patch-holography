"""Independent polar, causal and scale checks on the continuum kernel."""

from cmath import exp
from math import cos, pi, sin
from pathlib import Path
import runpy

from scipy.integrate import quad
from scipy.special import jv

F = runpy.run_path(str(Path(__file__).with_name("front.py")))


def test_hankel_integral():
    # Integrate the radial Bessel transform instead of eliminating the radius.
    e = 1 / 8
    for x in (0.7, 1.0, 1.2):
        for p, q in ((1.0, 0.0), (0.0, 1.0)):

            def integrand(u):
                return (
                    exp(-complex(e, x) * u)
                    * ((p + q) * jv(0, u) + (p - q) * jv(2, u))
                    / 2
                )

            y = complex(
                *(
                    quad(
                        lambda u: getattr(integrand(u), part),
                        0,
                        320,
                        epsabs=1e-11,
                        epsrel=1e-11,
                        limit=600,
                    )[0]
                    for part in ("real", "imag")
                )
            )
            assert abs(F["raw"](x, e, p, q) - y) < 1e-10
            assert abs(F["angular"](x, e, p, q) - y) < 1e-10


def test_longitudinal_sign_and_front():
    A, v, D, c = map(F.get, ("AREA", "V", "D", "C"))
    assert abs(D * c - A / (216 * pi * v * v)) < 1e-17
    for p, q in F["CASES"].values():
        early = F["raw"](0.75, 0, p, q)
        assert abs(early.imag) > 0.3
        assert abs(F["corrected"](0.75, 0, p, q).imag) < 1e-14
        assert abs(F["corrected"](1.5, 0, p, q).real) < 1e-14
        e = 2.0**-16
        expected = -pi * q * q / 2
        val = F["integral"](e, p, q)
        assert abs(val - expected) < F["bound"](e, p, q)


def test_symmetric_stars_and_scale():
    c, D = F["C"], F["D"]
    for n in (3, 5, 6):
        for phi in (0.0, 0.21, 0.72):
            for psi in (0.5, 2.0):
                pairs = [
                    (
                        sin(phi + i * 2 * pi / n) * sin(psi + j * 2 * pi / n),
                        cos(phi + i * 2 * pi / n) * cos(psi + j * 2 * pi / n),
                    )
                    for i in range(n)
                    for j in range(n)
                ]
                assert abs(sum(q * q for p, q in pairs) / len(pairs) - 0.25) < 1e-14
                # Common rotations only would not give this identity.
    for r in (2.0, 7.0, 11.0):
        e = 2.0**-12

        def angular_station(t):
            z = F["corrected"](c * t / r, e, 0.75, 0.25)
            return (D / r) ** 2 * (z * z).imag * F["window"](c * t / r)

        observed = quad(
            angular_station,
            r / (2 * c),
            3 * r / (2 * c),
            points=[r / c],
            epsabs=1e-18,
            limit=200,
        )[0]
        normalized = c * r * observed / (D * D)
        assert abs(normalized + pi / 32) < F["bound"](e, 0.75, 0.25)
