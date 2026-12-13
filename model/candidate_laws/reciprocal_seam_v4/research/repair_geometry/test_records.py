"""Receipt replay and independent checks on the reported observables."""

from pathlib import Path
import json
import numpy as np
import pytest

from ...runner import check
from . import camera, colour, exchange, geometry, neutral, orders, probe


def receipt(module):
    p = (
        geometry.BASE
        if module is geometry
        else Path(module.__file__).with_suffix(".json")
    )
    return json.loads(p.read_text())


@pytest.mark.parametrize(
    "module", [geometry, camera, exchange, orders, neutral, probe, colour]
)
def test_replay(module):
    check(module.read(), receipt(module))


def test_routing():
    import networkx as nx

    for x in receipt(geometry)["layouts"]:
        assert x["strict"] == [[0, 9], [3, 6]]
        assert x["keys"][x["centre"]] == 1553016904
    # A middle partner would require a third edge in the contracted graph.
    for y in [0, 1, 2]:
        h = nx.path_graph(3)
        h.add_edge(*sorted({0, 1, 2} - {y}))
        assert nx.is_tree(h) == (y != 1)


def test_odd_response():
    for trial in receipt(probe)["settings"].values():
        a = trial["centre"]
        np.testing.assert_allclose(a["odd"][:3], a["even"][:3], atol=1e-13)
        assert abs(a["odd"][3] - a["even"][3]) > 0.04
        np.testing.assert_allclose(
            np.array(a["odd"]) + a["even"], 2 * np.array(a["sharp"]), atol=2e-13
        )
        np.testing.assert_allclose(a["even"], a["identical"], atol=2e-13)


def test_cross_comparisons():
    words, b = colour.products()
    project, swaps = colour.reduced()
    m = receipt(colour)
    assert np.linalg.matrix_rank(b) == 5
    # Distinct determinant fragments overlap by one third, including signs.
    for z in project:
        gram = np.outer(z, z)
        row = colour.responses(gram, swaps, m["even"], m["odd"])
        assert row["peak"] < 1e-13
    # The first two records do not resolve the private phase on the gap control.
    for t in m["readings"]:
        for key in ("packed", "split", "packed_P", "split_P"):
            row = t[key]
            assert min(row["product"]) > -1e-12
            if t["count"] >= 4:
                assert row["phase"]["rms"] > 0.007
            if t["count"] == 2:
                assert (row["phase"]["rms"] > 0.09) == key.startswith("packed")
            if t["count"] == 37:
                assert max(row["return_37"]) < m["independent_max"]
    assert len(words) == 90


def test_small_signs():
    # Directly test both marker preparations, every pair and a full order copy.
    from itertools import combinations

    for n in (4, 6):
        v = exchange.tags(n)
        words = exchange.basis(n)
        twice = exchange.meter(n)
        for i, j in combinations(range(n), 2):
            s = colour.action(words, i, j)
            np.testing.assert_array_equal(twice[s][:, s], twice)
        copied = np.diag(twice) @ abs(v) ** 2 / (n * (n - 1))
        np.testing.assert_allclose(copied, [n / (4 * (n - 1))] * 2, atol=1e-14)
        np.testing.assert_allclose(abs(v[:, 0]), abs(v[:, 1]))


def test_order_and_swap():
    r = receipt(orders)
    for row in r["readings"]:
        for kind in ("packed", "split"):
            x = row[kind]
            assert x["class_tv"] > 0.3
            for cls in ("N", "P"):
                a = np.array(x["frequencies"][cls])
                b = np.array(x["frequencies"][cls + "_reversed"])
                assert (
                    abs(orders.tv(a, b) - 2 * orders.tv(a, x["copied_" + cls])) < 1e-13
                )
    # Across eight orthonormal evolved columns the two private combinations
    # remain orthogonal. Compare equal signs, the copied source and the split.
    unit = np.eye(8)
    x = (unit[0] - unit[1]) / np.sqrt(2)
    for y, expected in (
        (x, 0),
        ((unit[0] + unit[1]) / np.sqrt(2), 0.5),
        (unit[0], 0.25),
        ((unit[4] - unit[5]) / np.sqrt(2), 0.5),
    ):
        assert abs((1 - abs(x @ y) ** 2) / 2 - expected) < 1e-14
