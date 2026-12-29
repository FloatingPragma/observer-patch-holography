"""An observer-wide static choice of handedness cannot orient all contacts."""

from collections import Counter

import networkx as nx

from ...janus import network


# Bit h reverses home h. The witnesses depend only on the two native charts.
MASKS = (0x703D9, 0x87778888887777877887)


def obstruction(level):
    graph = nx.Graph(dict(enumerate(network.levels()[level][0].across.tolist())))
    ok, embedding = nx.check_planarity(graph)
    if not ok:
        raise ValueError("Expected the spherical chart")
    marked = set()
    cycles = [embedding.traverse_face(i, j, marked)
              for i in graph for j in graph[i] if (i, j) not in marked]
    pentagons = [row for row in cycles if len(row) == 5]
    incidence = Counter(tuple(sorted((i, j)))
                        for row in pentagons for i, j in zip(row, row[1:]+row[:1], strict=True))
    lower = (len(pentagons)+max(incidence.values())-1)//max(incidence.values())
    mask = MASKS[level]
    failures = sum(not ((mask >> i ^ mask >> j) & 1) for i, j in graph.edges)
    if len(pentagons) != 12 or lower != failures:
        raise ValueError("Unmatched orientation bound")
    return graph.number_of_edges(), lower
