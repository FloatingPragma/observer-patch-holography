"""An instrument that needs no fitted background on the tested transfer."""

from collections import Counter
import json
from pathlib import Path

from flint import fmpq as Q
import networkx as nx
import numpy as np
import pytest

from ..hinge.screen import Screen
from ..hinge_ratio.enclosure import radius
from . import crossing, journal


def test_two_clean_approaches():
    s = Screen(2)
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))

    def routes(v):
        starts = np.where(s.homes == v)[0]
        paths = (path for h in starts for path in nx.all_shortest_paths(graph, 5, h))
        return Counter(
            s.across[5].tolist().index(path[1]) for path in paths if len(path) <= 7
        )

    assert routes(14) == {1: 1}
    assert routes(56) == {0: 3, 2: 1}
    assert routes(125) == {2: 1}
    assert not routes(24) and not routes(23)
    for v in [14, 56, 125]:
        assert (
            min(nx.shortest_path_length(graph, 5, h) for h in np.where(s.homes == v)[0])
            == 6
        )
    for a, b in (*crossing.TRAIN, (14, 56), (14, 125)):
        assert all(not (a in row and b in row) for row in s.homes)
    # A radius-j neighbourhood in a trivalent graph has at most
    # 1+3*(2^j-1) homes, each with at most 75 launch units in these cases.
    bound = Q(1)
    for j in range(1, 6):
        size = 3 * (1 << j) - 2
        maximum = Q(75 * size, 60)
        bound *= 2 / (3 + 2 * maximum**2)
    error = radius(s.n_homes, 6, journal.UNIT)
    assert bound > Q(69, 10**16)
    assert bound - 2 * error > Q(1, 1 << 48)


def test_coincidences():
    result = crossing.survey()
    if result != json.loads(Path(__file__).with_name("crossing.json").read_text()):
        pytest.fail("Changed prediction, contrast or journal")
    x, y = result["calibrated"]
    assert x["ratios"] == y["ratios"]
    assert set(map(int, x["ratios"])) == set(crossing.HOMES)
    for row in (x, y):
        for bits in ["16", "8", "128"]:
            assert row["signals"][bits]["response"] == [1] * 8
        assert row["signals"]["0"]["response"] == [0] * 8
        assert row["spreads"]["48"] == [0, 0, 0, 1]
    assert y["signals"]["16"]["other_signing"] == [0] * 8
    test = result["untrained"]
    assert test["spreads"]["48"] == test["reversed"] == [0, 0, 0, 1, 1, 1]
    assert test["control"][:4] == [0, 0, 1, 1]
    assert test["spreads"]["0"] == [0] * 6
