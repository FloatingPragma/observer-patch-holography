"""Independent geometry, contact and receiver controls on the same seven names."""

import json
from itertools import product

import numpy as np
from scipy.spatial import ConvexHull

from . import path_volume as pv


def test_positions():
    sheet = pv.guide.registration()["1235"]
    xyz = pv.coordinates(sheet)
    assert np.array_equal(
        xyz,
        [
            [0, 0, 0],
            [0, 1, 0],
            [0, 1, -1],
            [0, 2, -1],
            [-1, 2, -1],
            [-1, 3, -1],
            [1, 1, -1],
        ],
    )
    paths = np.array(list(product(range(7), repeat=5)))
    i, j = pv.volumes(xyz, paths)
    masks = np.bitwise_or.reduce(1 << paths, axis=1)
    for mask in np.unique(masks):
        pts = xyz[(mask & (1 << np.arange(7))) != 0]
        size = 0
        if np.linalg.matrix_rank(pts - pts[0]) == 3:
            size = 6 * ConvexHull(pts).volume
        assert np.max(abs(i[masks == mask] - size)) < 1e-12
    mat = np.ones((len(paths), 5, 5))
    mat[:, :, 1:4] = xyz[paths]
    mat[:, :, 4] = np.arange(5)
    np.testing.assert_allclose(abs(np.linalg.det(mat)), j, rtol=0, atol=1e-12)
    assert (np.count_nonzero(i), np.count_nonzero(j)) == (8640, 8300)


def test_short_local_comparison():
    n = pv.n
    # Independent branch frequencies from +/- complementary word sums.
    s = pv.report()["complement"]
    for sign, item in zip([-1, 1], [s[0], s[2]], strict=True):
        w = (n.ID[:10] + sign * n.ID[::-1][:10]).T / np.sqrt(2)
        yes = 0
        for even in [1, -1]:
            trial = (n.ID + even * n.swap(2)) @ w / 2
            for g in (n.B, n.A, n.B):
                trial = g @ trial
            yes += np.linalg.norm((n.ID + even * n.swap(2)) @ trial / 2) ** 2 / 10
        assert abs(yes - item["agree"]) < 1e-13
        assert abs(yes - (199 + 6 * sign) / 320) < 1e-13
    assert np.all(np.subtract(s[0]["readings"], s[2]["readings"]) > 0)


def test_two_orientations_and_receipt():
    result = pv.report()
    reference = json.loads(pv.OUT.read_text())
    assert reference["manifest"] == result["manifest"]
    assert reference["reachable"] == result["reachable"] == 1351
    assert reference["stops"] == list(pv.STOPS)
    for col in ("plus", "minus", "smallest_loss"):
        np.testing.assert_allclose(result[col], reference[col], rtol=0, atol=2e-12)
    for key, got in result["readings"].items():
        np.testing.assert_allclose(got, reference["readings"][key], rtol=0, atol=2e-12)
    for key, spatial, absolute in [
        ("ash", 0.20166955583, 0.19554781799),
        ("oak", 0.18868759019, 0.18200943364),
    ]:
        a, _, b, _ = result["readings"][key]
        assert max(abs(a - spatial), abs(b - absolute)) < 1e-10
