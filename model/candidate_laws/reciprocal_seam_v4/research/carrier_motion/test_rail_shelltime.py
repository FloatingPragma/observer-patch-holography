"""Independent local pullback of the closed-launch ranges and Euclidean test."""

from fractions import Fraction as F
from itertools import combinations

import numpy as np
import pytest

from . import rail_shelltime as app
from .test_motion import same, saved


def test_write_readouts_and_change_of_source():
    r = app.make()
    same(r, saved("rail_shelltime"))
    for row in r["blanks"]:
        assert F(row["work"]) == F(row["t"], 27)
        x, y = ([F(a) for a in row[k][0]] for k in ("active", "parked"))
        assert [a - b for a, b in zip(x, y, strict=True)] == [F(4, 81)] * 4 + [0, 0]


def test_closed_pilot_pullback():
    r = saved("rail_shelltime")
    p, ix, _ = app.prepare(0)
    g = p.chart
    # Pull back the two successive magnetic increments to the launching
    # boundary, using the independently implemented electric row recursion.
    for i, x in enumerate(ix.values()):
        for j, y in enumerate(ix.values()):
            pull = [list(g.series(e, 1)) for e in g.boundary[y]]
            a, b = [-sum(row[k].get(x, F()) for row in pull) / 9 for k in (0, 1)]
            assert [a, a + b] == list(map(F, r["responses"][i][j]))
            if i != j:
                assert max(a, a + b) > 2 * app.THRESHOLD


def test_area_shapes_and_flat_failure():
    r = saved("rail_shelltime")
    T = {}
    for a, i in enumerate(app.STATIONS):
        for b, j in enumerate(app.STATIONS):
            if i != j:
                T[i, j] = next(
                    n + 1
                    for n, f in enumerate(r["responses"][a][b])
                    if F(f) > app.THRESHOLD
                )
    for h in r["shapes"]:
        vertices = h["vertices"]
        C = np.ones((5, 5))
        np.fill_diagonal(C, 0)
        for i, j in combinations(range(4), 2):
            C[i + 1, j + 1] = C[j + 1, i + 1] = T[vertices[i], vertices[j]] ** 2
        assert abs(np.linalg.det(C) / 288 - float(F(h["volume_square"]))) < 1e-12
    assert (
        0.9519
        < r["shapes"][2]["area_per_volume_to_two_thirds"]
        / r["shapes"][1]["area_per_volume_to_two_thirds"]
        < 0.952
    )
    with pytest.raises(ValueError, match="positive"):
        app.geometry(T, [3, 5, 9, 11])
