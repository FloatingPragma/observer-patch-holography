"""Cross-check the two orders separately against exact shortest transfers."""

from fractions import Fraction as F
import json
import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix

from . import chord_loop as h

b = h.b


def test_ordered_legs_and_resolution():
    data = h.read()
    assert data == json.loads(h.OUT.read_bytes())
    chart, _, _, _ = b.fc.echo.sphere_input.build(False)
    net = nx.Graph()
    for i, neighbours in enumerate(b.fc.graph(chart, 1)):
        for j, v in neighbours.items():
            net.add_edge(i, j, w=v)
    _, g, *_ = b.cap_mix.chart_data()
    c = csr_matrix(g["curl"])
    expected = [F(2, 19683), F(16, 19683), F(4, 2187), F(4, 59049)]
    assert [row["loop_count"] for row in data["loops"]] == [6, 6, 5, 7]
    assert [row["detector_degrees"] for row in data["loops"]] == [60, 60, 60, 90]
    for row, target in zip(data["loops"], expected, strict=True):
        n = row["loop_count"]
        assert float(target) > b.THRESHOLD + 4e-6
        for a, z in [row["faces"], row["faces"][::-1]]:
            legs = [(b.CENTRE, a), (a, z), (z, b.CENTRE)]
            d, k = zip(
                *(b.leading(net, chart.areas, i, j) for i, j in legs), strict=True
            )
            assert sum(d) == n and d[0] == d[2] == 2
            assert 2 * k[0] * k[1] * k[2] == target
            # Enable only the ordered kicks at the two earliest possible visits.
            q = np.zeros((len(g["area"]), 4))
            q[b.CENTRE] = 1
            p = np.zeros_like(q)
            for t in range(1, n + 1):
                p -= c.T @ (c @ q) / 3
                q += p / (3 * g["area"][:, None])
                if t == 2:
                    q[a, :2] += p[a, :2]
                if t == 2 + d[1]:
                    q[z, [0, 2]] += p[z, [0, 2]]
                hit = p[b.CENTRE] @ [1, -1, -1, 1]
                assert abs(hit - (float(target) / 2 if t == n else 0)) < 1e-12


def test_equal_rim():
    # Flat, one common spoke round trip s. Allow .000073 in each bearing.
    u = F(73, 10**6)
    assert 5 / (1 + F(1, 2) - u) < F(334, 100)
    assert F(708, 1000) ** 2 > F(1, 2)
    assert 6 / (1 + F(708, 1000) + u) > F(351, 100)
    # A common angular line element bounds d(90) by 1.5 d(60).
    assert 3 + F(3, 2) * (5 - 3) == 6
    k = F(3, 2) + 5 * u / (1 - 2 * u)
    assert 5 - 1 / (k - 1) < F(30015, 10000)
    # One further independent station interval removes the residual window.
    beacon = json.loads(b.OUT.read_bytes())
    station = next(r for r in beacon["beacons"] if r["face"] == 47)
    assert station["owner"] == 104 and station["interval_counts"] == 64
    direct = next(r for r in beacon["pairs"] if r["ports"] == [47, 7])
    assert direct["both_counts"] == 2
    upper = k * F(65, 63)
    last = h.read()["loops"][-1]
    lower = last["loop_count"] - 1 - max(last["spoke_counts"])
    assert upper < F(155, 100) and lower - upper > F(45, 100)
