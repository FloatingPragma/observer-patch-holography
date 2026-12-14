"""Independent receiver convention with occupied addresses listed in order."""

from collections import Counter, deque
from itertools import product

import networkx as nx
import numpy as np

from ..charged_words.words import group
from . import junction, turns


def ordered(weights, sector):
    """Solve for phases relating a moving-charge calculation to exterior hopping."""
    if any(v not in (0, 5) for v in sector.initial):
        raise ValueError("Only lowers and vacancies")
    phases = np.zeros(len(sector.words), int)
    phases[0] = 1
    todo = deque([0])
    while todo:
        i = todo.popleft()
        for k, (a, b) in enumerate(sector.edges):
            j = sector.swaps[k, i]
            lo, hi = sorted((sector.owners.index(a), sector.owners.index(b)))
            between = sector.words[i][lo+1:hi].count(5) if i != j else 0
            value = phases[i]*weights[k, i]*(-1)**between
            if phases[j] == 0:
                phases[j] = value
                todo.append(j)
            elif phases[j] != value:
                return None
    if np.any(phases == 0):
        raise ValueError("The swap orbit was not connected")
    return phases


def census():
    """All triples of idle or signed spatial half turns on the same junction."""
    results = Counter()
    for ports in product((group().unit, *turns.axes()), repeat=3):
        s = junction.source(ports=ports)
        exchange = ordered(s.weights, s) is not None
        seen = junction.contrast("parallel", ports)["difference"]
        if abs(seen-int(exchange)) > 1e-10:
            raise ValueError("Orbit and measured exchange disagree")
        results[sum(int(x != group().unit) for x in ports), exchange] += 1
    return [dict(active=k, minus=minus, count=count)
            for (k, minus), count in sorted(results.items())]


def trees(limit=7):
    """All unlabelled subcubic trees to the stated size, all filling counts."""
    graphs = sectors = words = transitions = 0
    for n in range(2, limit+1):
        for graph in nx.nonisomorphic_trees(n):
            if max(dict(graph.degree()).values()) > 3:
                continue
            graphs += 1
            edges = [(x, y) if i % 2 else (y, x)
                     for i, (x, y) in enumerate(graph.edges)]
            # Keep the electric seed independent of the loaded positions.
            f = [j-2 for j in range(len(edges))]
            for k in range(n+1):
                labels = {j: 5 if j < k else 0 for j in range(n)}
                for ports in (turns.axes(), turns.sparse()):
                    s = turns.Release(edges, labels, f, ports=ports)
                    if ordered(s.weights, s) is None:
                        raise ValueError("A closed transport missed the ordered sign")
                    sectors += 1
                    words += len(s.words)
                    transitions += s.swaps.size
    return dict(limit=limit, trees=graphs, releases=sectors, inputs=words, steps=transitions)
