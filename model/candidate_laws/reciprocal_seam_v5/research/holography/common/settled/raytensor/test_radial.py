"""Independent trace, range, smoothness and angular controls on one slice."""

import numpy as np

from . import radial as p


def test_trace_on_translated_balls():
    report = p.run()
    assert report["range"][1] < 0 < report["range"][0] < report["range"][2]
    for v in np.vstack([np.eye(3), [2, 1, -2]]):
        for y in ([0, 0, 0], [0.28, 0.19, 0.11], [-0.24, 0.57, 0.33]):
            c = p.screen.chart(np.array([y]))[0]
            for r in (0.06, 0.14, 0.21):
                # Neither formula uses the other one's integration weights.
                shape, correction = p.fixed_volume(c, r, v)
                h = c[3] * ((v @ v) / 6 - (v @ c[:3]) ** 2) / 7
                forecast = 4 / 5 * r**4 * np.sqrt(1 - r**2) * h
                np.testing.assert_allclose(
                    [shape, correction], forecast, atol=3e-15, rtol=0
                )


def test_radial_operator_and_doubled_quad_control():
    assert p.coeff(0.0) == 0
    assert abs(p.coeff(1e-4) / 1e-16 - 1.5) < 4e-8
    r = np.array([0.02, 0.16, 0.44, 0.75, 0.86])
    s = np.sqrt(1 - r**2)

    def strain(x):
        return np.sqrt(1 - x**2) * p.coeff(x)

    step = 1e-20
    deriv = strain(r + 1j * step).imag / step
    op = 2 * s**2 / r * deriv + (8 / r**2 - 6) * strain(r)
    np.testing.assert_allclose(op, 24 * s * r**2, rtol=0, atol=2e-11)
    assert np.all(abs(2 * op - 24 * s * r**2) > 0.009)


def test_tangential_agreement_and_radial_prediction():
    v = np.array([2, -1, 0.5])
    for r in (0.125, 0.5, 0.75):
        y = p.screen.chart(r * np.eye(3))
        h, correction, e = p.parts(y, v)
        axes = np.eye(4)[[1, 2, 0]]
        assert np.all(np.sum(axes * e, axis=1) == 0)
        assert np.max(abs(correction)) > 0.001
        assert h.shape == (3,)
        angular_average = p.ranges(v, r).mean(axis=0) / (r * (v @ v) / 42)
        np.testing.assert_allclose(angular_average, p.prediction(r), atol=2e-13, rtol=0)
