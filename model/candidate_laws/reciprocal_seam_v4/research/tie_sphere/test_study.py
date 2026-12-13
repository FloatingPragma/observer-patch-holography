"""Independently enumerate the first offered pass and check the complete replay."""

from collections import defaultdict
import json
from math import sqrt
from pathlib import Path

import networkx as nx
import numpy as np

from .study import LAUNCHES, PATH, chart, run


RECORD = json.loads(Path(__file__).with_name("result.json").read_bytes())


def test_replay():
    assert json.loads(json.dumps(run())) == RECORD
    assert RECORD["uniform_pair_counts"] == {"4": 862, "6": 1659}
    assert RECORD["calibration_16"] == [[0, 0, 0], [0.5, 0.5, 0], [1, 0.5, 0]]
    assert RECORD["parent_fixed"] == {"4": [1] * 3, "6": [1] * 3}


def test_independent_first_pass():
    graph, order = chart()
    lengths = dict(nx.all_pairs_shortest_path_length(graph))
    for col, launch in enumerate(LAUNCHES.values()):
        norm = sqrt(sum(abs(z) ** 2 for z in launch.values()))
        for mode in ("coherent", "dephased"):

            def record(z):
                return abs(z) ** 2 if mode == "coherent" else z

            data = {
                frozenset((PATH[i], PATH[j])): z / norm
                if mode == "coherent"
                else abs(z / norm) ** 2
                for (i, j), z in launch.items()
            }
            for _, i, j in order:
                end = {i, j}
                dest = defaultdict(float)
                for occupied, z in data.items():
                    if len(occupied & end) == 1:
                        dest[occupied] += z * (
                            (1 - 1j) / 2 if mode == "coherent" else 0.5
                        )
                        dest[occupied ^ end] += z * (
                            (1 + 1j) / 2 if mode == "coherent" else 0.5
                        )
                    else:
                        dest[occupied] += z
                data = dest
            for k in (4, 6):
                total = sum(
                    record(z) for (x, y), z in data.items() if lengths[x][y] <= k
                )
                assert (
                    abs(total - RECORD["all_contacts"]["1"][mode][str(k)][col]) < 1e-12
                )


def test_line_and_cut_graph_contrast():
    actual = RECORD["all_contacts"]["16"]
    line = RECORD["alternating_line"]["16"]
    local = RECORD["path_only"]["16"]
    assert line["coherent"]["4"][2] > 0.97
    assert local["coherent"]["4"][2] > 0.92
    assert max(actual["coherent"]["4"]) < 0.28
    assert np.max(np.abs(np.array(actual["coherent"]["6"]) - 1659 / 3160)) < 0.011
