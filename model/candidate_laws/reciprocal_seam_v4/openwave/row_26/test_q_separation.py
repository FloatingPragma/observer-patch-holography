"""Four closure records on the angular ruler from the registered outgoing ports."""

import json
from fractions import Fraction as F
from math import sqrt

import numpy as np

from ...charts import booked_generators
from ..row_27.rail_match import NAMES
from . import q_release as q
from . import screen_patch


def test_closure_contrasts_and_receivers():
    p, h, panel, ids = q.apparatus()
    data = json.loads(q.OUT.with_name("q_joint.json").read_bytes())
    assert data["manifest"] == p.faces["runs"]["level202-r3000"]
    tap, bk = tuple(data["Q"]), tuple(data["BK"])
    assert list(tap) == p.reg["panels"]["Q"]["tap"]
    assert set(tap).isdisjoint(p.faces["homes"].values())
    assert bk == (h["B"], h["K"])
    ab, cd = (h["A"], h["B"]), (h["C"], h["D"])
    assert panel.edges == ((h["B"], h["C"]), ab, cd)
    e = [q.sharp(h, panel, i, False) for i in ids]
    g = p.chart
    for word, start in zip(q.NAMES, e, strict=True):
        dx, dy = int("B" in word), -int("C" in word)
        delta = start.copy()
        for edge, value in e[0].items():
            delta[edge] -= value
        q.fb.add(delta, ab, -4 * dx)
        q.fb.add(delta, cd, -4 * dy)
        assert not any(delta.values())
        first, _ = q.fb.step(g, (start, [F()] * len(g.area)))
        assert 9 * first[tap] / 2 == -(dx + dy)
        assert (9 * first[bk] + 13) / 4 == 1 - dx + dy


def trit_steps():
    rays = booked_generators()[:, :3, :3]
    # Signed trit score on port k at analyser m, divided by two.
    return np.einsum("kij,mji->km", rays, rays - rays.conj()).real / 2


def test_paired_sign_ruler_and_held_separation():
    p = q.apparatus()[0]
    assert p.faces["rail_sha256"] == p.reg["rail_sha256"]
    ports = {NAMES[i] + NAMES[j]: k for i, j, k, *_ in p.reg["edges"]}
    assert [ports[s] for s in ("AB", "BC", "CD")] == [3, 2, 3]
    scores = trit_steps()

    def step(edge):
        return scores[ports[edge]]

    x, y, z = map(step, ("AB", "BC", "CD"))
    c = 1 / sqrt(5)
    np.testing.assert_allclose([x @ x, y @ y, x @ y], [1, 1, c], rtol=0, atol=1e-13)
    np.testing.assert_array_equal(x, z)
    # The same ruler resolves three directions on a larger set of guide homes.
    basis = np.stack([step("GA"), x, step("AJ")])
    assert np.linalg.det(basis @ basis.T) > 0.22
    paths = {"A": np.zeros_like(x), "B": x, "C": x + y, "D": x + y + z}
    pair = np.array([[paths[i], paths[j]] for i, j in q.NAMES])
    total = pair.sum(axis=1)
    np.testing.assert_allclose(
        total - total[0], [0 * x, -x, x, 0 * x], rtol=0, atol=1e-13
    )
    d2 = np.sum((pair[:, 0] - pair[:, 1]) ** 2, axis=1)
    sign = np.array([1, 0, 0, -1])
    np.testing.assert_allclose(
        d2, 2 + 2 * c + sign**2 + (2 + 2 * c) * sign, rtol=0, atol=1e-13
    )
    assert d2[0] > d2[1] > d2[3]
    # The balanced tangent passes a calibrated slope. The bias tangent fails.
    assert abs(d2 @ np.array([-1, 1, 1, -1]) / 2 + 1) < 1e-13
    assert d2[0] - d2[3] > 5.78


def test_even_corner_triangles():
    p, h, *_ = q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == screen_patch.src.MANIFEST
    names, links, parity = screen_patch.read()
    loc = {int(n): i for i, n in enumerate(names)}
    scores = trit_steps()
    c = 1 / sqrt(5)
    sites = [
        (p.reg["panels"]["Q"]["tap"], [7415, 7458, 7456]),
        ((h["B"], h["K"]), [7764, 7765, 7787]),
    ]
    for (a, b), corners in sites:
        rim = p.chart.boundary[p.chart.index[b, a]]
        nxt = dict(rim)
        assert len(rim) == len(nxt) == 6
        sides, raw = [], []
        for i, j in rim:
            k = list(links[loc[i]]).index(loc[j])
            assert links[loc[j], k] == loc[i]
            raw.append(scores[((3, 1, 10), (0, 2, 8))[parity[loc[i]]][k]])
        for u, v in zip(corners, corners[1:] + corners[:1], strict=True):
            i, j = 1597170000 + u, 1597170000 + v
            assert nxt[nxt[i]] == j and parity[loc[i]] == parity[loc[j]] == 0
            # Both even ends measure their outward directions to the same odd home.
            k, m = (list(links[loc[t]]).index(loc[nxt[i]]) for t in (i, j))
            sides.append(scores[(3, 1, 10)[k]] - scores[(3, 1, 10)[m]])
        triangle = np.array(sides)
        gram = triangle @ triangle.T
        np.testing.assert_allclose(triangle.sum(axis=0), 0, atol=1e-13, rtol=0)
        np.testing.assert_allclose(gram.diagonal(), 2 + 2 * c, atol=1e-13, rtol=0)
        assert abs(np.linalg.det(gram[:2, :2]) / 4 - 3 * (1 + c) ** 2 / 4) < 1e-13
        # Simply adding the six outgoing rows fails closure on the 8/10 pair.
        miss = np.sum(raw, axis=0)
        assert abs(miss @ miss - (2 - 2 * c)) < 1e-13
