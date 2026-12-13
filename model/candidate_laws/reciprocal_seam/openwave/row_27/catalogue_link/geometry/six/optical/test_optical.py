"""Launch each direction independently. Check timing, calibration and area controls."""

from fractions import Fraction as Q
import json

from sympy import Matrix, Rational, diff, eye, integrate, ones, sqrt, symbols, zeros

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.six.optical import (
    read as o,
)


def test_receipt():
    assert o.run() == json.loads((o.HERE / "readings.json").read_text())


def test_free_advances_and_endpoint_filters():
    data = json.loads((o.HERE / "readings.json").read_text())
    _, C, A = o.scale.pump.chart()
    drive = C[:, 0] - C[:, 1]
    J = A.inv() * C.T
    # Use a different sign and stored displacement on each run. Subtract
    # after two actual free advances on both copies, with the same drive.
    for send, receive in [(o.SEND, o.RECEIVE), (o.RECEIVE, o.SEND)]:
        ratios = zeros(3)
        for i, k in enumerate(send):
            w = next(row[-1] for row in data["send_then_receive"] if row[0] == k)
            pulse = zeros(C.rows, 1)
            pulse[k] = w
            baseline = (19 + 2 * i) * drive
            E = Matrix.hstack(baseline + pulse, baseline)
            B = Matrix.hstack(J * baseline, J * baseline)
            seen = []
            for _ in range(2):
                B -= J * E / 3
                E += C * B / 3
                seen.append((E[receive, 0] - E[receive, 1]) / w)
            assert seen[0] == -ones(3, 1) / 171
            for j in range(3):
                a, b = seen[0][j], seen[1][j]
                for f, g in [(i + 1, -2 * i + 1), (j - 4, j + 1)]:
                    a, b = f * a, f * b + g * a
                ratios[i, j] = b / a
        assert o.D * ratios * o.D.T == Rational(19, 18) * eye(2)
        # A path-specific timing change at just one pair is detectable.
        ratios[1, 2] += 1
        assert (o.D * ratios * o.D.T)[0, 1] == 1


def test_signed_tail_and_resolution():
    cert = o.certificate()
    z = Q(cert["discount"])
    for slope in (Q(-4), Q(4)):
        for sign in (-1, 1):
            # Infinite geometric tail attaining the separate coefficient bounds.
            f = 1 + slope * z + 214 * sign * z**2 / (1 - z)
            df = slope + 214 * sign * z * (2 - z) / (1 - z) ** 2
            assert abs(df / f - slope) <= Q(cert["tail_error"])
    e = Q(cert["mixed_error"])
    assert (Q(19, 18) - e) ** 2 - e**2 == Q(cert["determinant_floor"])


def test_local_proper_scales_cannot_be_read_from_equal_delay_data():
    x, y, u, v = symbols("x y u v")
    R, a, b = symbols("R a b", positive=True)
    # Endpoint delays may be nonlinear locally. The two aperture scales survive.
    t = sqrt(R**2 + (x - a * u) ** 2 + (y - b * v) ** 2) + x * y + u**2 * v
    H = Matrix(
        2, 2, lambda i, j: diff(t, (x, y)[i], (u, v)[j]).subs({x: 0, y: 0, u: 0, v: 0})
    )
    assert H.det() == a * b / R**2


def test_volume_conversion_and_invisible_conformal_bump():
    r, R, k, n = symbols("r R k n", positive=True)
    surface = k * R**2 + 2 * n * R**2
    volume = 3 * integrate((k + 3 * n) * r**4, (r, 0, R)) / R**3
    assert (surface - 2 * volume / 3 - (3 * surface - 2 * n * R**2) / 5).expand() == 0
    # Same endpoint lapses everywhere on the rim and at the centre,
    # optical metric unchanged. The interior integral is indispensable.
    bump = r**2 * (1 - r**2 / R**2)
    assert bump.subs(r, 0) == bump.subs(r, R) == 0
    assert -6 * integrate(r**2 * bump, (r, 0, R)) / R**3 == -12 * R**2 / 35


def test_two_shell_lapse_correction():
    x = symbols("x", positive=True)
    a, b, c = symbols("a b c")
    f = a + b * x**2 + c * x**4

    def moment(y):
        return 3 * integrate(y * x**2, (x, 0, 1))

    inner = sqrt(Rational(3, 7))
    assert (moment(f) - (7 * f.subs(x, inner) + 3 * f.subs(x, 1)) / 10).expand() == 0
    assert moment((1 - x**2) * (x**2 - Rational(3, 7)) ** 2) / 9 == Rational(16, 6615)
