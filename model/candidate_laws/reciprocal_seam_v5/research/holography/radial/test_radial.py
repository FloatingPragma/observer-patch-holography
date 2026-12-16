"""The local rules, inverse and shell arithmetic without archive access."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam_v5.dynamics import LOADS, STOCKS, Q, write
from model.candidate_laws.reciprocal_seam_v5.research.holography.radial.inverse import (
    paths,
    solve,
    trace,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.radial.replay import (
    HERE,
    results,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.radial.wave import (
    angular_mesh,
    exposure,
    forward,
    observations,
    profile36,
    third_signs,
)


def test_each_registered_branch():
    graph = np.array([[1], [0]])
    for x, y in STOCKS:
        for row in write(x, y):
            initial = np.array([LOADS[x], LOADS[y]])
            terminal = np.array([LOADS[row.left], LOADS[row.right]])
            circuit = trace(
                graph, graph * 0, initial, terminal, initial[:, None], graph * 0 + 1
            )
            delta = [Q[row.left] - Q[x], Q[row.right] - Q[y]]
            for i in (0, 1):
                field, _, ids, _ = solve(circuit, delta.__getitem__, exclude=i)
                assert i not in ids
                assert field[:, 0].tolist() == [row.flux, -row.flux]


def test_causal_order_and_path_kernel():
    # Three exchanges moving a single vacancy along an ordered chain.
    graph = np.array([[1, 3], [0, 2], [1, 3], [2, 0]])
    back = np.array([[0, 1], [0, 0], [1, 0], [1, 1]])
    start = np.array([0, 1, 1, 1])
    finish = np.array([1, 1, 1, 0])
    rank = np.array([[1, 0], [1, 2], [2, 3], [3, 0]])
    incoming = np.array([[0, -1], [1, 0], [1, 0], [1, -1]])
    delta = [1, -4, 3, 0]
    for tags in [rank, rank**3]:
        circuit = trace(graph, back, start, finish, incoming, tags)
        for i in range(4):
            f, _, ids, lengths = solve(circuit, delta.__getitem__, exclude=i)
            assert i not in ids and lengths == [3]
            assert f.tolist() == [[1, -128], [-1, -3], [3, 0], [0, -128]]
    with pytest.raises(ValueError, match="kernel"):
        list(paths({0: (0, 1), 1: (1, 2), 2: (2, 0)}))


def test_two_mesh_inverses_and_causal_cone():
    _, graph, _ = angular_mesh(1)
    n = len(graph)
    rank = np.tile([2, 1, 3], (n, 1))
    field = np.zeros_like(rank)
    field[7, 2] = -3
    data = exposure(field, rank)
    earliest, third = observations(graph, rank, data)
    assert (
        not len(earliest)
        and list(third) == [7]
        and list(third_signs(graph, rank, data)) == [7]
    )
    rank[graph[7, 0], :2] = 0
    assert not len(
        third_signs(graph, rank, data)
    )  # A missing comparison cannot certify quiet.
    for h in (2, 3):
        x = profile36(graph, data, h)
        assert np.count_nonzero(x) == 1 and x[3, 7] == -3 * 36 * h**3
        assert np.count_nonzero(forward(graph, x[:3], h)) == 0
        # Probe the entire basis of the angular tape, including both signs.
        for j in range(3 * n):
            y = np.zeros((3, n), dtype=np.int64)
            y.flat[j] = 1 if j % 2 else -1
            f = profile36(graph, y, h)
            assert np.array_equal(
                forward(graph, f, h), y * np.array([216, 1296, 7776])[:, None]
            )


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ, reason="requires the v5 sharp archive"
)
def test_mounted_campaign():
    actual = results(Path(os.environ["OPH_V5_OBSERVATIONS"]))
    assert json.dumps(actual, indent=2) + "\n" == (HERE / "results.json").read_text()
