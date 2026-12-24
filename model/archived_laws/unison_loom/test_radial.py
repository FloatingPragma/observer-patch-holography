"""Numerical and algebraic checks of the supplementary two-block comparison."""
import numpy as np

from . import radial


def test_moment_calculation():
    # Quadrature on two independent real normals with variance three.
    grid, weight = np.polynomial.hermite.hermgauss(60)
    for a, b in ((0., 0.), (1., 1.), (0., 3.), (1.2, 1.6)):
        square = (a+np.sqrt(6)*grid[:, None])**2+(b+np.sqrt(6)*grid[None, :])**2
        m = a*a+b*b
        for d in (-.06, -.02, 0., .025, .06):
            moment = weight @ np.exp(d * (square-m-6)) @ weight / np.pi
            np.testing.assert_allclose(np.log(moment), radial.log_mgf(d, m),
                                       atol=2e-13, rtol=0)


def test_ignores_face_constants_and_phases():
    t = np.arange(8).reshape(8, 1, 1)
    phase = t*np.array([.1, -.9])[None, None, :]
    amplitude = np.array([[1.5, 1.2], [2., 1.]])[None, :, :]
    def pair(z):
        return np.stack([z.real, z.imag], axis=-1).reshape(8, 2, 4)
    fixed = pair(amplitude*np.exp(1j*phase))
    moving = pair(amplitude*(1+.25*np.cos(t))*np.exp(1j*phase))
    ctrl = radial.statistics(moving, fixed)
    np.testing.assert_allclose(ctrl[0], 0., atol=1e-12)
    np.testing.assert_allclose(radial.statistics(moving, moving)[0], ctrl[1])
    assert all(row["log_e"] < 0 for row in radial.score(ctrl).values())


def test_archive_replay():
    results = radial.run()
    assert len(results["trials"]) == 8
    for key, pair in [("L1", [23.831, 14.321]), ("L2", [195.663, 83.514]),
                      ("shorter", [151.042, 59.240])]:
        log_e = [results[key][block]["log_e"] for block in ("three", "two")]
        np.testing.assert_allclose(log_e, pair, atol=.00051, rtol=0)
