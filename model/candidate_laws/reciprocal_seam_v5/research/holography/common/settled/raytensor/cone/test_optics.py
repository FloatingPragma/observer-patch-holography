"""Direct geometric tests independent of the activation and renewal tapes."""

import numpy as np

from . import optics as o


def test_mixed_tensor():
    # A finite pullback is used only if its first variation agrees with the
    # actual mixed perturbation, even at points outside the emission tip.
    for e, b, alpha, offset in o.CASES:
        p = np.r_[e, b]
        for y in [np.array([0.4, 0.1, -0.2, 0.6]), np.array([0.8, 0.4, 0.4, 0.5])]:
            got = o.metric(y, p, alpha, 1e-20j, offset).imag / 1e-20
            want = o.cross.metric(y, p, alpha, 1, offset) - o.cross.graph(y)[2]
            np.testing.assert_allclose(got, want, atol=2e-14, rtol=0)


def test_all_directions_and_mean():
    check = o.summary()
    assert check["directions"] == 96
    assert check["max_error"] < 3e-7
    assert check["max_mean_error"] < 1.5e-7
    secants = check["example_secant_minus_derivative"]
    assert 1e-7 < max(map(abs, secants["ray"])) < 2.5e-7
    assert max(map(abs, secants["mixture"])) < 5e-8


def test_tip_and_oblique_pure_gauge():
    axis = np.array([1, -2, 2]) / 3
    for r in o.RADII:
        h = o.pencil(0, r, axis, o.CASES[2], 0)
        expect = np.diag([r**2 - 1, 0, r**2, r**2])
        expect[0, 1] = expect[1, 0] = -1
        np.testing.assert_allclose(h, expect, atol=1e-14, rtol=0)
        # This family at alpha=0 is exactly a relabelling even at finite strength.
        assert abs(o.pair(r, axis, o.CASES[2], 0.005) - 1) < 2e-10


def test_clock_path_and_radius():
    r = 0.8
    direction = o.SIX[0]
    case = o.CASES[0]
    value = o.measured(r, direction, case)
    frozen = o.measured(r, direction, case, frozen=True)
    assert abs(frozen + (1 + 0.6) ** 2 / 7) < 1e-7
    assert frozen < 0 < value
    # A changed constant shell label cancels. Untracked radial drift survives.
    shifted = o.measured(r, direction, case, shift=0.28)
    moving = o.measured(r, direction, case, shift=0.28, drift=-0.21)
    assert abs(shifted - value) < 1e-7
    assert abs(moving - value + 0.21 / r**2) < 1e-7


def test_pressure_trace():
    for e, b, alpha, _ in o.CASES:
        norm2 = np.dot(b, b)
        # The source reconstructed at O is proportional to p p - g p².
        source = (
            4
            * alpha
            / 7
            * (np.outer(np.r_[e, b], np.r_[e, b]) - o.cross.ETA * (norm2 - e**2))
        )
        rev00 = source[0, 0] + np.trace(o.cross.ETA @ source) / 2
        for r in o.RADII:
            angular = np.mean([o.prediction(r, w, (e, b, alpha, 0)) for w in o.SIX])
            assert abs(6 * angular - (1 + r**2) * rev00 - r**2 * source[0, 0]) < 2e-14
