"""Direct Gram and curved constructions independent of the analytic bounds."""

import numpy as np
import pytest
from ..unison_aperture.inverse import Band
from .rings import classify, rings


@pytest.mark.parametrize("target,status", [(0, "four"), (-0.5, "negative")])
def test_ring(target, status):
    assert classify([Band(target - 0.019, target + 0.019)] * 5) == status
    # For equal edges every admissible distance matrix is in the
    # convex hull of these vertices. Check the analytic margin there.
    J = np.eye(5) - 0.2
    for i in range(32):
        D = np.zeros((5, 5))
        for k in range(5):
            c = target + (0.02 if i & (1 << k) else -0.02)
            D[k, (k + 1) % 5] = 1
            D[k, (k + 2) % 5] = 2 - 2 * c
        val = np.linalg.eigvalsh(-J @ (D + D.T) @ J / 2)
        if target == 0:
            assert val[1] > 0.15
        else:
            assert val[0] < -0.07
    # Build both constant-curvature polygons and take the tangent
    # comparisons directly, with positive inner product on tangents.
    phi = (1 + np.sqrt(5)) / 2
    w = phi**2 / (1 - target) - 1
    angles = np.arange(5) * 2 * np.pi / 5
    sign = 1 if w < 1 else -1
    r = np.sqrt(abs(1 - w) / (1 - np.cos(angles[1])))
    xyz = np.column_stack(
        [np.full(5, np.sqrt(1 - sign * r * r)), r * np.cos(angles), r * np.sin(angles)]
    )
    metric = np.diag([1, sign, sign])
    gram = xyz @ metric @ xyz.T
    np.testing.assert_allclose(np.diag(gram), 1, atol=1e-14)
    np.testing.assert_allclose(np.diag(gram, 1), w, atol=1e-14)
    a = np.roll(xyz, 1, axis=0) - w * xyz
    b = np.roll(xyz, -1, axis=0) - w * xyz
    np.testing.assert_allclose(
        np.diag(a @ metric @ b.T) / (1 - w * w), target, atol=1e-14
    )


def test_rings_without_embedding():
    graph = [[(i + 1) % 5, (i - 1) % 5] for i in range(5)]
    assert list(rings(graph)) == [[0, 1, 2, 3, 4]]
    assert classify([Band(-0.5, 0)] * 5) == "undecided"
