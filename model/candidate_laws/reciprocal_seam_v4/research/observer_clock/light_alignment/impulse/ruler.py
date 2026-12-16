"""Make the position and pulse calibration from the same signed first drops."""

from dataclasses import dataclass
from fractions import Fraction

import networkx as nx
import numpy as np
from scipy.sparse import csc_matrix

from ..bearings import solid, survey


SCALE = 600000
RADIUS = 38


@dataclass(frozen=True)
class Ruler:
    points: np.ndarray
    trace: Fraction
    silent: int
    corners: np.ndarray
    incidence: csc_matrix
    area6: int


def recover(live):
    graph = survey.reconstruct(survey.acquire()[0])
    solid.bands(graph)
    nodes = solid.coordinates(graph, *solid.solve(graph))
    # Resolve each pulse coordinate to 1/100000, then average exactly.
    x = np.array([[6*round(Fraction(1000*(SCALE//6)*int(a), solid.SCALE))
                   for a in v] for v in nodes], dtype=np.int64)
    if np.max(abs(x)) > RADIUS*SCALE:
        raise ValueError("Check the range of the face scores")
    jumps = graph.edges @ x
    total = sum(int(y)**2 for y in jumps.flat)
    trace = Fraction(6*total, 9*int(graph.area6.sum())*SCALE**2)
    faces = [set(row.indices.tolist()) for row in graph.edges.tocsr()]
    at = {}
    for i in live:
        corners = sorted(set().union(*(faces[k] for k in graph.ports[i])))
        if corners:
            if len(corners) not in (2, 3):
                raise ValueError("Check the pulse corners")
            at[i] = x[corners].sum(axis=0)//len(corners)
    silent = set(live)-set(at)
    for group in nx.connected_components(live.subgraph(silent)):
        boundary = set().union(*(set(live[i]) for i in group))-silent
        if len(boundary) != 1:
            raise ValueError("Need a separate harmonic extension")
        anchor, = boundary
        for i in group:
            at[i] = at[anchor]
    points = np.array([at[i] for i in sorted(live)])
    if (points**2).sum(axis=1).max() > (RADIUS*SCALE)**2:
        raise ValueError("Position exceeds the cut range")
    return Ruler(points, trace, len(silent), x, graph.edges, int(graph.area6.sum()))
