"""The signed Level 4 port survey fixes every increment on the six-site path."""

import json
from pathlib import Path

from flint import arb, ctx
import networkx as nx
import numpy as np

from ..row_26 import slab

PATH = (288, 291, 290, 481, 483, 480)
# x in units a, y in units b. Height vanishes relative to the first holder.
XY = np.array([(0, 0), (1, -1), (2, -2), (3, -1), (2, 0), (1, 0)])


def test_all_five_increments():
    arm, names, _, inc, pairs, raw, grid, error = slab.recover(4)
    saved = json.loads(slab.OUT.read_text())[3]
    assert saved["archive_sha256"] == arm["archive_sha256"]
    assert saved["manifest_sha256"] == slab.MANIFESTS[3]
    slab.pilot()
    ids = np.searchsorted(names, PATH)
    np.testing.assert_array_equal(names[ids], PATH)
    edges = inc.indices.reshape(-1, 2)
    graph = nx.Graph()
    graph.add_edges_from(edges)
    bridges = {frozenset(edge) for edge in nx.bridges(graph)}
    ports = []
    for t, (i, j) in enumerate(zip(ids[:-1], ids[1:], strict=True)):
        assert frozenset([i, j]) in bridges
        (k,) = np.flatnonzero((edges == sorted([i, j])).all(axis=1))
        sign = int(inc[k, j])
        assert sign == -inc[k, i] and abs(sign) == 1
        ports.append(tuple(pairs[k, ::sign]))
        dx, dy = XY[t + 1] - XY[t]
        # Four columns of the pilot solution in half units x, z, y_b, y_a.
        np.testing.assert_array_equal(sign * raw[k], [2 * dx, 0, 2 * dy, 0])
        assert np.all(abs(grid[j] - grid[i] - sign * raw[k] * slab.S) <= 2 * error)
    assert ports == [(1, 2), (1, 2), (0, 3), (2, 1), (2, 0)]


def test_repeated_displacements_and_timing():
    def jump(i, j):
        return XY[j] - XY[i]

    np.testing.assert_array_equal(jump(1, 4), jump(2, 3))
    np.testing.assert_array_equal(jump(0, 5), jump(5, 4))
    np.testing.assert_array_equal(jump(0, 1) + jump(2, 3), 2 * jump(5, 4))
    assert np.linalg.det([jump(0, 1), jump(2, 3)]) != 0

    # The support of a local change follows the contact sequence.
    def earliest(i, j, start):
        sites = {i}
        for count in range(1, 7):
            for k in range((count + start) % 2, 5, 2):
                pair = {k, k + 1}
                if sites & pair:
                    sites |= pair
            if j in sites:
                return count
        raise AssertionError("unreachable")

    for i, j, cut, visits in [(1, 4, 0, 3), (2, 3, 1, 1), (0, 5, 1, 5), (5, 4, 1, 1)]:
        assert earliest(i, j, cut) == earliest(j, i, cut) == visits
    data = json.loads(Path(__file__).with_name("outside_pulse.json").read_text())
    for edge in ([1, 4], [4, 1]):
        k = data["edges"].index(edge)
        assert (
            data["reference"][2][k][3] - data["reference"][2][k][2] > data["unit"] / 40
        )


def test_height_relative_to_observer_zero():
    _, names, _, _, _, _, grid, error = slab.recover(4)
    z = grid[:, 1]
    with ctx.workprec(128):
        unit = ((1 - 1 / arb(5).sqrt()) / 2).sqrt() / (2 * slab.S)

        def height(q):
            return arb(int(q), int(error[1])) * unit

        # The same error bound controls each extremum, even with ties.
        lo, hi = height(z.min()), height(z.max())
        assert arb("-.400272720") < lo < arb("-.400272718")
        assert arb(".300903954") < hi < arb(".300903956")
        for site in PATH:
            mid = height(z[np.searchsorted(names, site)])
            assert arb(".088712711") < mid < arb(".088712713")
            assert hi - mid < arb(".2122") < mid - lo
