"""Independent projection onto the tangent of the spherical quadric, plus native signs."""

import numpy as np

from . import angular_meter as meter, colour_modes, exchange_form, round_pilot as pilot


LOSS = np.array([0, colour_modes.SLOW, colour_modes.FAST])
DIRECTIONS = np.vstack((np.eye(4), np.array([1, -2, 3, 4]) / np.sqrt(30)))


def image(n, t, anchor, d):
    weights = 1 - d * LOSS
    pair = np.delete(weights, anchor)
    y = np.r_[t * np.sqrt(weights[anchor]), n * np.sqrt(np.repeat(pair, 2))]
    return y / np.linalg.norm(y)


def gauss(n, t, anchor, d):
    if t == 0:
        return 6.0  # open subset of a unit equator
    y = image(n, t, anchor, d)
    weights = 1 - d * LOSS
    q = np.diag(
        np.r_[-1.0, np.repeat(t * t * weights[anchor] / np.delete(weights, anchor), 2)]
    )
    normal = q @ y
    assert abs(y @ normal) < 1e-13
    proj = np.eye(5) - np.outer(y, y) - np.outer(normal, normal) / (normal @ normal)
    shape = proj @ q @ proj / np.linalg.norm(normal)
    return 6 + np.trace(shape) ** 2 - np.trace(shape @ shape)


def test_scalar_from_quadric():
    eps = 1e-4
    for anchor in range(3):
        for t in (0.0, 0.5, 1.0, 2.0):
            for n in DIRECTIONS:
                assert abs(gauss(n, t, anchor, 0) - 6 * (1 + t * t)) < 1e-12
                derivative = sum(
                    w * gauss(n, t, anchor, j * eps)
                    for j, w in ((-2, 1), (-1, -8), (1, 8), (2, -1))
                ) / (12 * eps)
                assert abs(pilot.slope(n, t, anchor) - derivative) < 1e-8


def test_signed_angles_at_all_three_preparations():
    k, h = (np.array(v, complex) for v in exchange_form.group(12, "CD"))
    u = pilot.modes()
    np.testing.assert_allclose(u.conj().T @ (k + h / 3) @ u, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(u.conj().T @ h @ u, -np.diag(LOSS), atol=1e-12)
    for anchor, t in ((0, 1.0), (0, 0.0), (1, 0.5), (2, 2.0)):
        x, y = DIRECTIONS[1], DIRECTIONS[-1]
        a, b = pilot.launch(x, t, anchor), pilot.launch(y, t, anchor)
        for z in (a, b):
            assert abs(np.linalg.norm(z) - 1) < 1e-13

        def cd(left, right):
            return meter.read(left, right)[:, 2:4].sum(axis=1)

        observed = cd(a, b) / np.sqrt(cd(a, a) * cd(b, b))
        target = [
            image(x, t, anchor, d) @ image(y, t, anchor, d) for d in (-1 / 6, 0, 1 / 6)
        ]
        np.testing.assert_allclose(observed, target, rtol=0, atol=2e-12)
