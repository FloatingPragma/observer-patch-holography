"""What the endpoint test cancels, and what the independent wave changes."""

import json
from pathlib import Path

import networkx as nx
import numpy as np
import pytest

from ..hinge.screen import Screen
from . import crossing, transit


@pytest.mark.parametrize("level", [0, 1, 2])
def test_directed_intervals(level):
    s = Screen(level)
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))
    assert nx.is_connected(graph) and not nx.is_bipartite(graph)
    # Distinct calibrations and changing delays. The endpoint test must cancel them.
    n = s.n_homes
    for t in (0, 1, 5):
        times = {
            (i, j): 10000 + j * j % 103 + 3 * t * j - i * (t + 2)
            for i, j in graph.to_directed().edges
        }
        check = transit.excess(graph, times)
        assert not any(check.values())
        assert not any(transit.responses(s, times).values())
        for j in graph[0]:
            times[0, j] += 1
        assert not any(transit.excess(graph, times).values())
        times[0, next(iter(graph[0]))] += 1
        assert any(transit.excess(graph, times).values())
    if level == 0:
        design = np.zeros((len(times), 2 * n))
        for index, (i, j) in enumerate(times):
            design[index, i] = design[index, n + j] = 1
        assert np.linalg.matrix_rank(design) == 2 * n - 1
        assert (
            np.linalg.matrix_rank(np.column_stack((design, list(times.values()))))
            == 2 * n
        )
    if level == 2:
        _, _, edges = next(transit.loops(s))
        h, i, _ = edges[0]
        single = {k: int(k == (h, i)) for k in times}
        assert any(transit.responses(s, single).values())


def test_held_out():
    rows = transit.survey()
    if rows != json.loads(Path(__file__).with_name("transit.json").read_text()):
        pytest.fail("Changed wave response")
    assert rows["determinant_sign"] in (-1, 1)
    for row in rows["runs"]:
        assert row["changed"] == list(crossing.HOMES)
        assert row["readings"][0]["contacts"] == 24
        assert row["readings"][0]["outside"]
        assert row["readings"][0]["nonlinear"]
