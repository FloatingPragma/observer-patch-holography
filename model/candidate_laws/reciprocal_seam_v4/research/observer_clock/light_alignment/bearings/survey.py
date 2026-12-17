"""Recover a difference graph from signed responses without using face addresses."""

from collections import defaultdict, deque
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csc_matrix, diags, eye

from ..pair_source import loops, pulse

ERROR = 1e-8
DENOMINATOR = 1024


@dataclass(frozen=True)
class Reports:
    ports: dict
    drop: csc_matrix


@dataclass(frozen=True)
class Graph:
    edges: csc_matrix
    area6: np.ndarray
    ports: dict

    @property
    def laplacian(self):
        return (self.edges.T @ self.edges).tocsc()

    @property
    def drop(self):
        return self.edges @ diags(2/(3*self.area6)) @ self.edges.T


def dimensions(ports, path):
    return [sorted({e for home in path[:n] for e in ports[home]}) for n in (1, 2, 3)]


def acquire():
    """Probe each oriented link. Return the report and the calibration fixture separately."""
    chart, _, _ = loops.geometry()
    curl, area = pulse.faces(chart)
    ports = defaultdict(list)
    for i, (a, b) in enumerate(chart.seams):
        ports[a].append(i)
        ports[b].append(i)
    # Columns are separate unit changes, after dividing the two-run difference
    # by its issued charge. All incident flux differences start at zero.
    initial = eye(len(chart.seams), format="csc")
    flux = -loops.H*(curl.T @ initial)
    visit = initial+loops.H*curl @ (diags(1/area) @ flux)
    return Reports(dict(ports), (initial-visit).tocsc()), (curl, area)


def distinct(data):
    """Collapse equal or reversed responses only while finding neighbours."""
    drop = data.drop.tocsr()
    if drop.shape[0] != drop.shape[1] or not np.isfinite(drop.data).all():
        raise ValueError("Invalid response array")
    rows = []
    for i in range(len(drop.indptr)-1):
        a, b = drop.indptr[i:i+2]
        rows.append({j: v for j, v in zip(drop.indices[a:b], drop.data[a:b], strict=True)
                     if abs(v) > ERROR})
    groups = {}
    copies = {}
    for i, row in enumerate(rows):
        if not row:
            continue
        if row.get(i, 0.) <= ERROR:
            raise ValueError("Missing self response")
        # A parallel pair attains both diagonal readings in absolute value.
        j = min(k for k, v in row.items()
                if abs(abs(v)-row[i]) <= 2*ERROR
                and abs(abs(v)-rows[k].get(k, 0.)) <= 2*ERROR)
        copies[i] = (j, 1 if row[j] > 0 else -1)
        if i == j:
            groups[i] = row
    return {i: {j: v for j, v in row.items() if j in groups and i != j}
            for i, row in groups.items()}, copies


def stars(rows):
    """Three mutually visible reports share a node iff the sign product is positive."""
    by_edge = {i: set() for i in rows}
    nodes = {}
    weights = []
    for i, row in rows.items():
        for j, v in row.items():
            if j < i:
                continue
            common = [k for k in row.keys() & rows[j].keys() if row[k]*v*rows[j][k] > 0]
            key = tuple(sorted([i, j, *common]))
            if key not in nodes:
                k = round(2/(3*abs(v)))
                if not 1 <= k <= DENOMINATOR:
                    raise ValueError("Outside the area calibration")
                nodes[key] = len(weights)
                weights.append(k)
            by_edge[i].add(nodes[key])
            by_edge[j].add(nodes[key])
    if not by_edge or any(len(pair) != 2 for pair in by_edge.values()):
        raise ValueError("Two distinguishable endpoints required on each active report")
    return by_edge, np.asarray(weights, dtype=np.int64)


def reconstruct(data):
    rows, copies = distinct(data)
    ends, area6 = stars(rows)
    start = min(rows)
    labels = {start: dict(zip(sorted(ends[start]), (-1, 1), strict=True))}
    pending = deque([start])
    while pending:
        i = pending.popleft()
        for j, v in rows[i].items():
            if j in labels:
                continue
            common, = ends[i] & ends[j]
            other, = ends[j]-{common}
            sign = labels[i][common]*(1 if v > 0 else -1)
            labels[j] = {common: sign, other: -sign}
            pending.append(j)
    if len(labels) != len(rows):
        raise ValueError("Disconnected response")
    entries = [(i, f, s*t) for i, (j, s) in copies.items() for f, t in labels[j].items()]
    row, col, values = zip(*entries, strict=True)
    edges = csc_matrix((values, (row, col)), shape=(data.drop.shape[0], len(area6)),
                       dtype=np.int64)
    graph = Graph(edges, area6, data.ports)
    if abs(graph.drop-data.drop).max() > ERROR:
        raise ValueError("The reciprocal readings disagree with the reconstructed graph")
    return graph
