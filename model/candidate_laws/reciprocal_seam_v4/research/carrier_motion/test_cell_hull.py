"""Independent volume checks, exact degeneracies and an off-alphabet control."""

from itertools import combinations

import numpy as np
import pytest
from flint import arb, ctx
from scipy.spatial import ConvexHull

from . import cell_hull as h
from . import cell_verify as check


def test_hull_of_all_sites_and_five_means():
    panels = h.make()["panels"]
    history = check.direct()[0]
    witness = check.load("hull")["panels"]
    data = check.json.loads(check.b.INPUT.read_bytes())
    for i, p in enumerate(panels):
        x = np.asarray(check.b.ruler(data, i)["points"])
        for key, points in [("seven_markers", x), ("five_means", history @ x)]:
            lo, hi = p[key]["volume"]
            assert 0 < lo < ConvexHull(points).volume < hi
            np.testing.assert_allclose([lo, hi], witness[i][key]["volume"], atol=1e-10)
        assert p["seven_markers"]["ambiguous_signs"] == 9
        assert p["seven_markers"]["volume"][0] > 0.3837
        assert p["seven_markers"]["volume"][1] < 0.4001
        assert p["five_means"]["volume"][0] > 0.00325
        cert = p["with_common_finite_directions"]
        exact = 5 * np.sqrt(2 / 5 - 2 / (5 * np.sqrt(5))) / 6
        assert cert["volume"][0] < exact < cert["volume"][1]
        assert cert["cones_in_basis_tetrahedra"] == {"2467": "2", "34567": "3"}
        assert cert == panels[0]["with_common_finite_directions"]


def test_coplanar_markers_and_interior_apex():
    # A cube with an interior marker tests a different, non-simplicial hull.
    v = np.arange(8)
    pts = np.vstack(
        [[0, 0, 0], np.stack([2 * ((v >> i) % 2) - 1 for i in range(3)], axis=1)]
    )
    for x in [pts, np.roll(pts, 3, axis=0)]:
        _, total = h.cone_units(x - x[0])
        assert total == 48
    tetra = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]])
    for p in [tetra, tetra[[2, 4, 3, 0, 1]]]:
        q = {
            t: arb(int(h.det3(*(p[list(t[1:])] - p[t[0]])))) / 6
            for t in combinations(range(5), 4)
        }
        lo, hi = h.hull(5, q)["volume"]
        assert lo < 1 / 3 < hi and hi - lo < 1e-10


def test_direction_premise_is_falsifiable():
    p = check.load("probe")
    panel = p["panels"][0]
    er, _ = h.reader.errors(p)
    D = h.reader.ranges(panel, p)[0]
    with ctx.workprec(120):
        d = [[arb(x, er) for x in row] for row in D]
        h.discrete(d)
        d[0][1] = d[1][0] = arb(1.002, er)
        with pytest.raises(ValueError, match="Finite direction"):
            h.discrete(d)
        d[0][1] = d[1][0] = arb(1, 0.1)
        with pytest.raises(ValueError, match="unresolved"):
            h.discrete(d)
