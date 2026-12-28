"""Choose a complete set of circuit and endpoint comparisons from the paid contact survey."""
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
JUNCTION = runpy.run_path(str(HERE.parent / "read.py"))
PRIME = 1009


def calibration():
    return json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))


def edge(u, v):
    return (min(u, v), max(u, v))


def path_row(route, links):
    counts = Counter(edge(u, v) for u, v in zip(route, route[1:]))
    return [counts[e] for e in links]


def circuits(graph, length):
    def extend(path):
        first, last = path[0], path[-1]
        if len(path) == length:
            if first in graph[last] and path[1] < last:
                yield (*path, first)
            return
        for nxt in graph[last]:
            if nxt > first and nxt not in path:
                yield from extend((*path, nxt))
    for site in sorted(graph):
        yield from extend((site,))


def independent(row, basis):
    values = [v % PRIME for v in row]
    for pivot, prior in sorted(basis.items()):
        multiple = values[pivot]
        if multiple:
            values = [(v - multiple * w) % PRIME for v, w in zip(values, prior)]
    pivot = next((i for i, v in enumerate(values) if v), None)
    if pivot is None:
        return False
    inv = pow(values[pivot], -1, PRIME)
    basis[pivot] = [v * inv % PRIME for v in values]
    return True


def programme():
    doors = JUNCTION["survey"](calibration()["ordinary"])
    graph = {u: sorted(v for v in vs if v is not None) for u, vs in enumerate(doors)}
    links = sorted({edge(u, v) for u, vs in graph.items() for v in vs})
    split = {u: vs for u, vs in graph.items() if len(vs) == 2}
    assert len(links) == 54 and len(split) == 6
    target_rank = len(links) - len(split)
    selected, rows, basis = [], [], {}
    for length in range(3, len(graph) + 1):
        for route in circuits(graph, length):
            row = path_row(route, links)
            if independent(row, basis):
                selected.append(route)
                rows.append(row)
            if len(basis) == target_rank:
                break
        if len(basis) == target_rank:
            break
    assert len(selected) == target_rank
    for u, (a,b) in split.items():
        row = [int(e == edge(u, a)) - int(e == edge(u, b)) for e in links]
        assert independent(row, basis)
        rows.append(row)
    assert len(basis) == len(links)
    return links, selected, split, rows
