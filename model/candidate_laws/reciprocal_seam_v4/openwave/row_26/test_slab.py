"""Enclosures for every observer and preselected comparisons from the full charts."""

import json
from flint import arb, arb_mat, ctx
import numpy as np
from sympy import Matrix

from . import slab as s


def test_all_heights():
    saved = json.loads(s.OUT.read_bytes())
    for level, expected in enumerate(saved, 1):
        actual = s.report(level)
        # The rounded trial grid and its residual can differ by platform.
        assert max(actual.pop("residual_bound_over_grid")) < 1000000
        assert max(expected.pop("residual_bound_over_grid")) < 1000000
        # Endpoints can tie. Recheck each saved witness against the current solution.
        _, names, hops, b, pairs, raw, grid, error = s.recover(level)
        actual.pop("witnesses")
        for i, endpoints in enumerate(expected.pop("witnesses")):
            v = grid[np.searchsorted(names, endpoints), i]
            assert np.ptp(grid[:, i]) - (v[1] - v[0]) <= 2 * error[i]
        for new, old in zip(
            actual.pop("span_millionths"), expected.pop("span_millionths"), strict=True
        ):
            assert max(new[0], old[0]) < min(new[1], old[1])
        assert (
            abs(actual.pop("aspect_upper_ppm") - expected.pop("aspect_upper_ppm")) <= 1
        )
        assert actual == expected
        assert np.count_nonzero(raw[:, 1]) == [14, 25, 56, 124][level - 1]
        assert set(raw[:, 1]) == {-1, 0, 1}
        # Deleting all mixed reports on the same links leaves two projected
        # dimensions and removes exactly the source of every transverse change.
        assert np.any(b.T @ raw[:, 1])
        planar = raw.copy()
        planar[:, 1] = 0
        assert not np.any(b.T @ planar[:, 1])
        # Integer minors witness independence of the two terms forming y.
        for table, rank in ((raw, 4), (planar, 3)):
            vectors = b.T @ table
            assert Matrix(np.unique(vectors, axis=0).tolist()).rank() == rank
        assert np.linalg.norm(b @ grid[:, 1] / s.S) ** 2 < np.count_nonzero(raw[:, 1])
        assert hops < 100


def positions(level):
    _, names, _, _, _, _, grid, error = s.recover(level)
    a, b = [((1 + t / arb(5).sqrt()) / 2).sqrt() for t in [1, -1]]

    def point(v):
        u, w, y, q = [
            arb(int(c), int(e)) / (2 * s.S) for c, e in zip(v, error, strict=True)
        ]
        return (a * u, b * y + a * q, b * w)

    return {int(i): point(row) for i, row in zip(names, grid, strict=True)}


def bearing(p, q):
    v = [a - b for a, b in zip(p, q, strict=True)]
    r = sum(a * a for a in v).sqrt()
    assert r > 0
    return tuple(a / r for a in v)


def test_calibration_and_port_frame():
    g, (a, b) = s.pilot()
    # Recompute 3D local Gram matrix from the two long/thin units.
    xyz = np.column_stack(
        [s.SIGNS[:, 0] * a, s.SIGNS[:, 2:] @ [b, a], s.SIGNS[:, 1] * b]
    )
    np.testing.assert_allclose(
        xyz @ xyz.T, g[np.ix_(s.PORTS, s.PORTS)], atol=1e-13, rtol=0
    )


def test_observers_cannot_surround_every_source():
    with ctx.workprec(160):
        for level, site, low, high in [
            (2, 291, -340, 1),
            (4, 290, -378, 16),
            (4, 481, -915, 18),
        ]:
            places = positions(level)
            for j, q in places.items():
                if j != site:
                    z = bearing(q, places[site])[2]
                    assert low < 1000 * z < high
            assert -low * high * 3 < 1000000


def row(v):
    x, y, z = v
    return [1, x, y, z, x * x - z * z, y * y - z * z, x * y, y * z, z * x]


SETS = [
    (2, 291, [56, 68, 144, 201, 203, 275, 280, 288, 302], 33),
    (4, 290, [302, 387, 727, 732, 1280, 4992, 4993, 4995, 5054], 26),
    (4, 481, [290, 302, 342, 387, 727, 1282, 1283, 1294, 5054], 10),
    (4, 147, [93, 1613, 234, 355, 361, 1611, 4260, 452, 235], 2),
]


def test_signed_predictions():
    with ctx.workprec(160):
        for level, site, holders, budget in SETS:
            points = positions(level)
            design = arb_mat([row(bearing(points[i], points[site])) for i in holders])
            assert abs(design.det()) > 0
            inv = design.inv()
            weights = [inv[0, j] for j in range(9)]
            assert sum(map(abs, weights)) < budget
            if site == 147:
                assert min(weights) > arb(".048")
            else:
                assert min(weights) < 0
            # On the same design, test the constant and an independent angular
            # prediction. Degree three is a deliberate failing calibration.
            coeffs = arb_mat([[k] for k in [2, 3, 5, 7, -1, 0, 8, 2, 9]])
            readings = design * coeffs
            result = inv * readings
            assert (result[0, 0] - 2).contains(0)
            assert abs(result[0, 0] - 2) < arb(".1")
            cubic = arb_mat([[design[i, 1] ** 3] for i in range(9)])
            assert abs((inv * cubic)[0, 0]) > arb(".0001")
