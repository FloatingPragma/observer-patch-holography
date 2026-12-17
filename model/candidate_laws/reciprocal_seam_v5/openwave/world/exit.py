"""Which claims survive a change in the field record made between two visits?"""

import json

import networkx as nx
import numpy as np

from . import stress


def region(panel):
    names, edges, _ = panel
    graph = nx.Graph(e for k, e in enumerate(edges) if k not in stress.MAIN)
    centre = names.index(1118)
    inside = sorted(nx.single_source_shortest_path_length(graph, centre, cutoff=2))
    if len(inside) != 9 or not nx.is_tree(graph):
        raise ValueError("Wrong aperture")
    return inside, graph


def survival(sector, inside, lists):
    """Cumulative exit probabilities by launch. No normalization on survival."""
    basis = np.eye(len(sector.words))
    mask = [j for j, word in enumerate(sector.words) if word.index(5) in inside]
    # In each launch the field belongs to the same sector as its stock.
    per = len(sector.layers)
    u = np.column_stack([sector.evolve(per, basis[j]) for j in mask])
    order = sorted(range(len(mask)), key=lambda i: sector.words[mask[i]].index(5))
    block = u[mask, :][np.ix_(order, order)]
    live = np.eye(len(mask))
    tracked = np.eye(len(mask))
    steps = []
    for _ in range(lists):
        # Only exterior holders report tag sightings. Negative reports
        # distinguish no interior alternative. The control also records position.
        live = block @ live
        tracked = abs(block) ** 2 @ tracked
        steps.append((1 - (abs(live) ** 2).sum(0), 1 - tracked.sum(0)))
    return np.asarray(steps)


def report():
    reg = stress.panel()
    names, edges, rows = reg
    cell = stress.selected(rows, edges)
    fields = list(cell)
    assert [-f[11] for f in fields] == [0, 0, 3, 3]
    inside, graph = region(reg)
    data = np.array(
        [survival(stress.probe(reg, f, stress.MAIN), inside, 16) for f in fields]
    )

    assert np.max(abs(data[::2] - data[1::2])) < 1e-11
    assert np.min(np.diff(data, axis=1)) > -1e-11
    assert np.max(np.ptp(data[:, :, 1], axis=0)) < 1e-11
    raw = data[::2, :, 0]
    source = inside.index(names.index(1118))
    cumulative = raw.sum(2)
    kept = [1, 2, 3, 6, 16]

    def samples(x):
        return [round(float(x[k - 1]), 12) for k in kept]

    return {
        "manifest": stress.stream.PIN,
        "home": stress.BASE + 1118,
        "interior": [stress.BASE + names[i] for i in inside],
        "contacts_per_list": {
            str(stress.BASE + name): graph.degree[i] for i, name in enumerate(names)
        },
        "lists": kept,
        "exited_sum_by_J": [samples(series) for series in cumulative],
        "tracked_sum": samples(data[0, :, 1].sum(1)),
        "mixture_sum_difference": samples((cumulative[1] - cumulative[0]) / 32),
        "central_exit_by_J": [samples(arm[:, source]) for arm in raw],
        "mixture_central_difference": samples(
            (raw[1, :, source] - raw[0, :, source]) / 32
        ),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
