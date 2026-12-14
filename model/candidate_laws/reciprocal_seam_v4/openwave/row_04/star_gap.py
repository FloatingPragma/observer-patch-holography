"""Terminal electric witnesses of a split on the registered Level 1 star."""

from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...research.registered_persistence import quartet as q

OUT = Path(__file__).with_suffix(".json")


def classify(s):
    graph = nx.Graph(s.edges)
    for w in s.words:
        lower = s.owners[w.index(5)]
        positive = [s.owners[w.index(k)] for k in (1, 2, 3)]
        alone = not any(graph.has_edge(lower, i) for i in positive)
        yield alone, alone and nx.is_connected(graph.subgraph(positive))


def read():
    source, edges, s = q.source()
    launch, measure = q.instrument(s)
    ops = [q.contact(s, k) for k in range(len(edges))]
    alone, split = np.array(list(classify(s))).T
    fields = np.array(s.fluxes)
    price = (fields**2).sum(axis=1)
    assert price[split].min() == 20
    vector = launch, launch
    stops = []
    for n in range(4):
        if n:
            active = s.layers[n - 1]
            if n == 3:
                held = q.step(s, vector, (3,), ops)[0]
                assert not held[split].any()
            vector = q.step(s, vector, active, ops)
        v = vector[0]
        assert abs(measure(v)["sign"] - 1) < 1e-12
        p = abs(v) ** 2
        stops.append([round(float(p[mask].sum()), 12) for mask in (alone, split)])
    reach = p > 0
    assert alone[reach & (fields[:, 5] == 3)].all()
    assert np.all(price[reach & split] == 20)
    (target,) = np.unique(fields[reach & split], axis=0)
    # At the split these readings all agree. Find every smallest certificate.
    different = fields[reach & ~split] != target
    for size in range(1, len(edges) + 1):
        choices = [
            list(js)
            for js in combinations(range(len(edges)), size)
            if different[:, js].any(axis=1).all()
        ]
        if choices:
            break
    return dict(
        source=source,
        edges=edges,
        layers=s.layers,
        isolation_and_connected_split=stops,
        price_units=[int(price[0]), int(price[split].min())],
        last_field=target.tolist(),
        minimum_link_sets=choices,
        split_last_exchange_held=0,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
