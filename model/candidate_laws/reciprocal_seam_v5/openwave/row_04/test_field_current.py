"""Infer the sense of transfer from recorded first-list charge frequencies."""

import json
from math import pi

import networkx as nx
import numpy as np

from . import field_forecast as f

R = 0.005


def branches():
    saved = json.loads(f.OUT.read_bytes())
    for case, rec in zip(f.field_sites.cases(), saved["cases"], strict=True):
        names = case["keys"]
        graph = nx.Graph()
        graph.add_edges_from(
            (i, names.index(peer))
            for i, peers in enumerate(case["peers"])
            for peer, active in zip(peers, case["edges"][i], strict=True)
            if active
        )
        assert nx.is_tree(graph)
        for (homes, _, u), b in zip(f.panel(case), rec["branches"], strict=True):
            i, j, _ = homes
            assert names[i] == rec["tag"] and names[j] == b["neighbour"]
            cut = graph.copy()
            cut.remove_edge(i, j)
            side = np.array([nx.has_path(cut, j, x) for x in range(len(names))])
            yield case, homes, u, b["rows"], side


def test_sense_from_one_list():
    flips, both_outward = [], []
    for case, (i, j, _), _, rows, side in branches():
        plus, minus = [np.array(rows[key]["early"])[:, 0] for key in ("+pi/2", "-pi/2")]
        a, b = (plus - minus) / 2
        assert -a - R > 0.191 and b - R > 0.096
        # Projection of every possible final position relative to the two launches.
        points = np.asarray(case["xyz"])
        edge = points[j] - points[i]
        along = ((points - points[i]) * edge).sum(axis=2)
        assert np.all(along[side] >= 0) and np.all(along[~side] <= 0)
        assert np.array_equal(along[j], (edge**2).sum(axis=1))

        # Bound actual currents without fitting any probability of an onward hop.
        if side.sum() == 1:
            lower, upper = plus[1] - R, minus[1] + R
        elif (~side).sum() == 1:
            lower, upper = 1 - plus[0] - R, 1 - minus[0] + R
        else:
            assert len(side) == 5 and side.sum() == 2
            _, _, layers = f.field_release.layout(case)
            first, second = [
                k for k, layer in enumerate(layers) if any(j in e for e in layer)
            ]
            assert first < second and any(set(e) == {i, j} for e in layers[first])
            lower = plus[1] - R
            upper = (minus[1] + R) * (1 - plus[0] + R) / lower
        assert lower - 0.2 > 0.047
        if upper < 0.2:
            assert upper - 0.2 < -0.004
            flips.append(case["tag_charge"] - case["bg"])
        else:
            assert (~side).sum() == 1 and 0.8 - minus[0] - R > 0.14
            both_outward.append(case["keys"][0])
    assert len(flips) == 13 and set(flips) == {-3, 1, 3, 4}
    assert both_outward == [1512738930, 1576438400, 1512331892, 1514104166]


def test_signed_quadrature_and_full_vector():
    for case, homes, u, rows, side in branches():
        i, j, _ = homes
        design = f.model(u, homes)
        gain = np.abs(design[1][2]).sum()
        assert gain < 8.85
        banks = []
        for sign, key in [(1, "+pi/2"), (-1, "-pi/2")]:
            y = f.forecast(design, rows[key]["early"])["launch"][2]
            assert sign * y - gain * R > 0.75
            v = f.field_release.launch(case, sign * pi / 2, partner=j)

            # Exchange part of the edge price for a phase twist on the peer.
            def price(turn, left=v[i], right=v[j]):
                return pi / 4 * abs(left - np.exp(1j * turn) * right) ** 2

            assert abs((price(pi / 2) - price(-pi / 2)) / 2 - sign * pi / 5) < 1e-13
            banks.append(abs(u @ v) ** 2)
        diff = (banks[0] - banks[1]) / 2
        assert min(diff[side]) >= -1e-13 and max(diff[~side]) <= 1e-13
        assert diff[side].sum() > 0.191
        points = np.asarray(case["xyz"])
        edge = points[j] - points[i]
        shift = np.einsum("k,kcd->cd", diff, points - points[i])
        assert np.all((shift * edge).sum(axis=1) > 0.096 * (edge**2).sum(axis=1))
        mixed = f.forecast(design, rows["mixed"]["early"])["launch"][2]
        assert abs(mixed) <= gain * R
        control = 0.8 * abs(u[:, i]) ** 2 + 0.2 * abs(u[:, j]) ** 2
        np.testing.assert_allclose(
            (banks[0] + banks[1]) / 2, control, atol=1e-13, rtol=0
        )
