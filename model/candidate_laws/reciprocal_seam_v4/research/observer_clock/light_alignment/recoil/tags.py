"""Three tagged pulses on separate stopped copies of the charged apparatus."""

from fractions import Fraction
from itertools import pairwise
import json

import networkx as nx
import numpy as np
from scipy.sparse.linalg import splu
from sympy import Rational

from ..joint_price import bath
from ..pair_source import loops, pulse
from .....openwave.row_26 import port_tags


def coefficients(chart, curl, a, b):
    """First three field coefficients on the two signed ports, exactly."""
    def drop(i):
        result = {}
        for face, direction in zip(curl.getrow(i).indices, curl.getrow(i).data, strict=True):
            for edge, sign in chart.curl[face].items():
                result[edge] = result.get(edge, 0)+Fraction(int(direction*sign), chart.areas[face])
        return result

    x, y = drop(a), drop(b)
    if x.get(b, 0) or y.get(a, 0):
        raise ValueError("The chosen first step must vanish")
    two = -sum(value*y.get(e, 0) for e, value in x.items())/27
    cube = sum(value*t*y.get(f, 0) for e, value in x.items() for f, t in drop(e).items())
    return two, 4*two+cube/243


def reception(fixture, links, initial):
    """All eight signs, with both local sends after the corresponding reading."""
    curl, area = fixture
    tags = np.asarray(port_tags.SIGNS.tolist(), dtype=float)
    a, b = curl[links].toarray()
    field = np.repeat(initial[:, None], len(tags), axis=1)
    flux = np.zeros((curl.shape[1], len(tags)))
    reports = []
    for k in range(4):
        reports.append(field[links])
        if k in (0, 1):
            flux += np.outer(a, tags[:, k])
        if not k:
            flux += np.outer(b, tags[:, 2])
        flux -= (curl.T @ field)/3
        field += (curl @ (flux/area[:, None]))/3
    x, y = np.array(reports).transpose(1, 0, 2)
    return np.column_stack((y @ tags[:, :2], x @ tags[:, 2]))/8, y[2].mean()


def compare():
    chart, d, _ = loops.geometry()
    graph = nx.Graph()
    graph.add_edges_from(chart.seams)
    solve = splu((d.T @ d).astype(float).tocsc()).solve
    fixture = pulse.faces(chart)
    panels = []
    for i, link in enumerate(bath.LINKS):
        # Use the lowest other neighbour at each end of the contact.
        edges = [tuple(sorted((x, min(set(graph[x])-set(link))))) for x in link]
        ports = [chart.index[e] for e in edges]
        value, third = coefficients(chart, fixture[0], *ports)
        if abs(value) <= Fraction(1, 100):
            raise ValueError("Unresolved second step")
        expected = np.zeros((4, 3))
        expected[2, 0] = expected[2, 2] = expected[3, 1] = float(value)
        expected[3, 0] = expected[3, 2] = float(third)
        runs = []
        for park in (12, 18):
            def gradient(x):
                path = nx.shortest_path(graph, park, x)
                wire = loops.route(chart, dict.fromkeys(pairwise(path), (1-2*i)*bath.J))
                return d @ solve((d.T @ wire).astype(float))
            root, tip = map(gradient, link)
            for label, field in (("held", root), ("balanced", (root+tip)/2), ("tip", tip)):
                signed, mean = reception(fixture, ports, field)
                error = float(abs(signed-expected).max())
                if error > 1e-12:
                    raise ValueError("Signed propagation and exact prediction disagree")
                runs.append(dict(park=park, label=label, unsigned=float(mean), error=error))
        arrivals = [(next(k for k, x in enumerate(column) if abs(x) > .005), value)
                    for column in signed.T]
        panels.append(dict(link=link, ports=edges, tag=str(value), runs=runs,
                           clocks=port_tags.display(arrivals, 0),
                           rate_control=port_tags.display(arrivals, 0, Rational(21, 10))))
    return dict(manifest_sha256=bath.source.waves.step.PIN, panels=panels)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
