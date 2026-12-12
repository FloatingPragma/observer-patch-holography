import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.flight.recoil import (
    release as r,
)


def test_90_words_and_isolated_line():
    data = r.run()
    assert data["per_work"]["0"] > data["per_work"]["0.1"] > 0 > data["per_work"]["1.0"]
    formula = r.r.derived(0.0)[0][0] * r.r.UNIT
    np.testing.assert_allclose(formula, data["material_amplitude"], rtol=1e-11)
    np.testing.assert_allclose(
        list(data["average"].values()), [2, 1, 1, 1, -1], atol=2e-9
    )


def test_rotated_receivers():
    for angle in np.arange(24) * np.pi / 12:
        n = np.array([np.cos(angle), np.sin(angle)])
        for radius in [1.0, 42.0, 135.8]:
            np.testing.assert_allclose(
                radius * r.tensor(radius * n),
                np.eye(2) + 2 * np.outer(n, n),
                atol=1e-14,
            )
        x = np.cos(angle) ** 2
        out = r.read(n)
        np.testing.assert_allclose(out["inward"], 5 - 8 * x, atol=1e-9)
        np.testing.assert_allclose(
            2 * out["drift_minus_free"] + 5 * out["normal_stress_half"], 3, atol=2e-9
        )


def test_sharp_minimum():
    u = 5 / 14
    out = r.read(np.sqrt([u, 1 - u]))
    np.testing.assert_allclose(
        [out["drift_minus_free"], out["normal_stress_half"]], 3 / 7, atol=3e-9
    )


def test_two_different_dispersion_controls():
    # independently compute the radial coordinate acceleration by tracing
    # narrow wave fronts, allowing their velocities to rotate.
    def check(a, b):
        def velocity(x, p):
            radius = np.linalg.norm(x)
            k = np.linalg.norm(p)
            N = x / radius
            n = p / k
            z = N @ n
            return n - ((a - b * z * z) * n + 2 * b * z * N) / radius

        def launch(n, gain):
            x = np.array([1.0, 0.0])
            z = n[0]
            # Hamilton equations at the point of release.
            dp = gain * (-(a + b * z * z) * x + 2 * b * z * (n - z * x))

            def v(x, p):
                q = p / np.linalg.norm(p)
                return q + gain * (velocity(x, p) - q)

            h = 0.0001
            vel = v(x, n)
            return (v(x + h * vel, n + h * dp)[0] - v(x - h * vel, n - h * dp)[0]) / (
                2 * h
            )

        for phi in np.linspace(0, np.pi, 13):
            n = np.array([np.cos(phi), np.sin(phi)])
            delta = 0.0002
            np.testing.assert_allclose(
                (launch(n, -delta) - launch(n, delta)) / (2 * delta),
                a + 2 * b - (2 * a + 3 * b) * n[0] ** 2,
                atol=2e-7,
            )

    check(1, 2)
    check(1, 1)


def test_optical_chord_and_endpoints():
    # Quadrature directly from the reconstructed tensor. Both endpoints
    # are on one circle. Compare at fixed circumferential radius.
    nodes, weights = np.polynomial.legendre.leggauss(96)
    for radius in (30, 160):

        def leg(phi):
            b, length = radius * np.cos(phi / 2), radius * np.sin(phi / 2)
            return length * sum(
                weight * r.tensor(np.array([b, length * t]))[1, 1]
                for t, weight in zip(nodes, weights, strict=True)
            )

        for angle in [0.25, 1.05, 2 * np.pi / 3]:
            s, cosine = np.sin(angle / 2), np.cos(angle / 2)
            val = leg(angle)
            for lapse in [0, 1, 1.5, 2, 3]:
                proper = val + 2 * s * (lapse - 1) - 2 * s * lapse
                np.testing.assert_allclose(proper, 6 * (np.arctanh(s) - s), atol=1e-13)
            step = 1.0e-5
            angular = (leg(angle + step) - leg(angle - step)) / (2 * step)
            # divide angular momentum by optical circumference radius R+a
            bend = 2 * (angular - cosine) / (s * radius)
            np.testing.assert_allclose(bend, 6 * s / (cosine * radius), atol=2e-10)
