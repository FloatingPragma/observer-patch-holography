"""Count incoming singles across equal-size cuts, withholding the tested contact."""

import json
from collections import Counter, defaultdict

import networkx as nx

from . import eligibility, frames, stress

COMMON = {785, 796, 1106, 1107, 1105, 1104}
REGIONS = {7: COMMON | {787}, 11: COMMON | {790}}


def boundary(panel, region):
    names, edges, _ = panel
    graph = nx.Graph((names[a], names[b]) for a, b in edges)
    assert len(region) == 7 and nx.is_connected(graph.subgraph(region))
    return {
        k: int(names[a] not in region)
        for k, (a, b) in enumerate(edges)
        if (names[a] in region) != (names[b] in region)
    }


def count(cut, incoming):
    """Only the recorded loads on the inside ends enter this score."""
    return sum(incoming[k][i] == 1 for k, i in cut.items())


def projections(panel):
    names, edges, _ = panel
    lengths = {}
    for chart, _, view in frames.frames()[1]:
        triple = []
        for k in (7, 8, 11):
            u, v = [view[stress.BASE + names[i]] for i in edges[k]]
            triple.append(sum((a - b) ** 2 for a, b in zip(u, v, strict=True)))
        assert lengths.setdefault(str(chart), triple) == triple
    return lengths


def report():
    panel = stress.panel()
    _, edges, archive = panel
    cuts = {k: boundary(panel, r) for k, r in REGIONS.items()}
    cells, gate = Counter(), Counter()
    controls = defaultdict(Counter)
    checked = 0
    for (field, incoming, terminal), mass in eligibility.histories(panel).items():
        # One incoming single on the three outgoing branches, before any guard.
        assert sum(incoming[k][i] == 1 for k, i in ((7, 0), (8, 0), (11, 1))) == 1
        if field[4] != 3:
            continue
        checked += 1
        cell = tuple(
            2 if incoming[k] == (1, 1) else int(field[k] != 0) for k in (7, 11)
        )
        cells[cell] += mass
        # Separate terminal-only comparison using the same sharp records.
        t = int(all(terminal[h] == 1 for h in edges[8]))
        gate[cell] += t * mass
        for k, cut in cuts.items():
            a = count(cut, incoming)
            assert k not in cut and a == int(incoming[k] != (1, 1))
            assert count({j: 1 - i for j, i in cut.items()}, incoming) == len(cut) - 1
            active = sum(all(terminal[h] == 1 for h in edges[j]) for j in cut)
            controls[k, cell][t * active] += mass
    for (k, cell), hist in controls.items():
        observed = sum(v * w for v, w in hist.items())
        assert 4 * observed == cells[cell] * (2 - int(cell[int(k == 11)] == 2))
    assert archive[4]["flux"] == 3
    return {
        "manifest": stress.stream.PIN,
        "guarded_histories": checked,
        "cuts_inside_end": {
            str(k): [[j, i] for j, i in cut.items()] for k, cut in cuts.items()
        },
        "archive_counts": [
            count(cut, [r["incoming"] for r in archive]) for cut in cuts.values()
        ],
        "cells": [[*cell, cells[cell], gate[cell]] for cell in sorted(cells)],
        "projected_squared_7_8_11": projections(panel),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
