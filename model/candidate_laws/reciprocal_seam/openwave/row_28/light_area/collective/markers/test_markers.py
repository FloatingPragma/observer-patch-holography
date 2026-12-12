"""Compare direct mean evolution, unweighted path reach and receiver controls."""

from fractions import Fraction as Q
import json
import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective.markers import (
    read,
)


def test_replay():
    assert read.record(read.pilot.geometry()) == json.loads(
        (read.HERE / "record.json").read_bytes()
    )


def test_support_from_undirected_adjacency():
    _, cols, _, _, _, _, _, _, _ = read.pilot.geometry()
    graph = nx.Graph(
        tuple(pair) for pair in read.pilot.signs(cols).values() if len(pair) == 2
    )
    dist = nx.single_source_shortest_path_length(graph, 0)
    reach = {j: nx.single_source_shortest_path_length(graph, j) for j in graph[0]}
    data = json.loads((read.HERE / "record.json").read_bytes())
    for row in data["groups"]:
        d = row["distance"]
        footprint = {
            i: {j for j in reach if reach[j][i] == d - 1} for i in dist if dist[i] == d
        }
        assert len(footprint) == row["rims"]
        seen = set()
        for j, i, ratio in row["pivots"]:
            assert footprint[i] - seen == {j} and 0 < Q(ratio) <= 1
            seen.add(j)
        assert seen == set(reach)
        if d == 5:
            assert sorted(i for i, r in footprint.items() if r == {3}) == list(
                range(95, 107)
            )
            assert sorted(i for i, r in footprint.items() if 4 in r) == list(
                range(107, 117)
            )
            # If equal response need not imply equal footprint, a consistent
            # positive allocation exists. Give each source one area unit.
            area = {
                i: sum(Q(1, sum(j in r for r in footprint.values())) for j in ports)
                for i, ports in footprint.items()
            }
            assert sum(area.values()) == 4 and min(area.values()) > 0
            assert len({area[i] for i in area if len(cols[i]) == 6}) > 1
    assert sorted(
        i for i in dist if dist[i] == 2 and max(dist[j] for j in graph[i]) == 2
    ) == [2, 10]


def test_timing_control():
    data = json.loads((read.HERE / "record.json").read_bytes())
    groups = {
        r["rim"]: {j: (Q(a), Q(b)) for j, a, b in r["third_group"]}
        for r in data["local"]
    }
    assert all(a == 0 for a, _ in groups[2].values())
    assert groups[2][20] == (0, Q(-7, 486))
    assert groups[6][20][0] == Q(5, 27)
