"""Check charge readings, the dual projection and two distinct transverse controls."""

import networkx as nx
import numpy as np

from . import sphere_input as m


def nonzero(chart, mean):
    return {
        i: round(float(v), 10)
        for i, v in chart.divergence(mean.tolist()).items()
        if abs(v) > 1e-10
    }


def test_registered_input():
    chart, link, mean = m.prepare()
    note = m.read()
    assert note["level"] == 3 and note["seed"] == 2026120113
    assert note["link"] == [84, 87] and note["priority"] == 31
    assert note["paths"] == [[116, 84], [344, 84], [119, 116, 84]]
    assert mean.shape == (1671,) and len(chart.owners) == 1278
    assert chart.index[link] == 123 and chart.sides[123] == ((40, 1), (41, -1))
    assert chart.areas[40] == chart.areas[41] == 1
    graph = nx.Graph(chart.seams)
    graph.remove_edge(*link)
    assert nx.is_connected(graph)
    for route in note["paths"]:
        assert len(route) == 1 + nx.shortest_path_length(graph, route[0], 84)
    assert nonzero(chart, mean) == {84: -3, 116: 1, 344: 1, 119: 1}
    assert abs(mean[123] + 0.598089964609) < 1e-11
    assert abs(mean @ mean - 4.303371918968) < 1e-11
    assert not np.array_equal(mean, np.round(mean))
    assert abs(chart.reading(mean, 87, 84) + mean[123]) < 1e-15


def test_dual_projection_and_shift():
    chart, link, mean = m.prepare()
    seam = chart.index[link]
    # Drop one redundant face. Exact signed boundary, no area rescaling.
    c = np.zeros((len(chart.seams), chart.faces - 1))
    for j, face in enumerate(chart.curl[1:]):
        for i, sign in face.items():
            c[i, j] = sign
    assert c.shape[1] == len(chart.seams) - len(chart.owners) + 1
    # The integer paths carry the same charges but also a circulation.
    route = np.zeros(len(mean))
    route[[chart.index[x] for x in [(84, 116), (84, 344), (116, 119)]]] = [-2, -1, -1]
    assert nonzero(chart, route) == nonzero(chart, mean)
    assert max(abs(c.T @ route)) >= 1 and np.linalg.norm(c.T @ mean) < 1e-10
    impulse = np.zeros_like(mean)
    impulse[seam] = 1
    transverse, pulse = (
        c @ np.linalg.solve(c.T @ c, c.T @ np.column_stack([route, impulse]))
    ).T
    np.testing.assert_allclose(route - transverse, mean, atol=2e-12, rtol=0)
    assert abs(pulse[seam] - 0.321687583124) < 1e-11
    assert abs(pulse @ pulse - pulse[seam]) < 1e-12
    # Shifting the lower to 87 has a winding component. Its projection
    # would preserve the charge record but erase the two signed face kicks.
    other = mean + 3 * impulse
    assert nonzero(chart, other) == {87: -3, 116: 1, 344: 1, 119: 1}
    assert nonzero(chart, other - 3 * pulse) == nonzero(chart, other)
    np.testing.assert_allclose(c.T @ other, 3 * c[seam], atol=1e-11, rtol=0)
    # Least transverse cost for centering this contact at equal prices.
    change = (-1.5 - mean[seam]) / pulse[seam] * pulse
    assert nonzero(chart, change) == {}
    assert abs((mean + change)[seam] + 1.5) < 1e-12
    assert abs(change @ change - 2.528669910225) < 1e-11
    assert abs(change @ mean) < 1e-11
