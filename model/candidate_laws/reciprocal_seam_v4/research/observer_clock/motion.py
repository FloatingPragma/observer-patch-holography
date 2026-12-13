"""Infer a change of range despite unknown reply delay. Track a private answer on a path."""

from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...source import check_chart
from ..registered_persistence.read import bank, measure
from ..free_records.box import cli
from .echo import calendar, echo


def separate(changes):
    # Use doubled units so asymmetric errors and failed assumptions remain visible.
    return max(changes) - min(changes), max(changes) + min(changes)


def panel(survey):
    edges = survey["ordered_edges"]
    graph = nx.Graph(edges)
    anchors = sorted(i for i in graph if graph.degree(i) == 1)
    schedule = calendar(edges)
    period = len(schedule)
    assert period == survey["period"]
    vectors = {}
    for j in graph:
        for delay in (0, 1, 2):
            r = []
            for i in anchors:
                if i == j:
                    # A co-located response is timed locally at the detector.
                    r.append(delay)
                else:
                    n = echo(schedule, i, j, delay=delay)[1]
                    r.append((n - 1) // period)
            vectors[j, delay] = np.array(r)
    count = remote = 0
    for (x, a), (y, b) in product(vectors, repeat=2):
        d, k = separate(vectors[y, b] - vectors[x, a])
        assert d == 2 * nx.shortest_path_length(graph, x, y) and k == 2 * (b - a)
        count += 1
        remote += int(x not in anchors and y not in anchors)
    for i in anchors:
        (j,) = graph.neighbors(i)
        keep = [k for k, a in enumerate(anchors) if a != i]
        # Without i its neighbour with one extra wait is indistinguishable.
        np.testing.assert_array_equal(vectors[i, 0][keep], vectors[j, 1][keep])
    return dict(
        anchors=[survey["owners"][i] for i in anchors],
        owners=survey["owners"],
        resolved_pairs_including_delays=count,
        remote_only=remote,
        first_responses=[
            [vectors[i, d].tolist() for d in range(3)] for i in range(len(graph))
        ],
    )


def histories(c, stops):
    # Each mark measures only presence of the private subspace. No sign read until the end.
    edges = tuple(tuple(t["edge"]) for t in c["contacts"])
    blocks = {}
    for j, s in enumerate(bank(edges, {16: 1, 12: 1}, (-1, -2), 0)):
        assert s.exterior == (3, 0, 0)
        gates = [expm(-1j * s._generator(m)) for m in s.layers]
        seen = [s.owners[w.index(2 + j)] for w in s.words]
        branches = {(0,): s.launch()}
        for n in range(1, max(stops) + 1):
            branches = {r: gates[(n - 1) % len(gates)] @ v for r, v in branches.items()}
            if n in stops:
                branches = {
                    r + (i,): v * (np.array(seen) == i)
                    for r, v in branches.items()
                    for i in s.owners
                }
        for r, v in branches.items():
            blocks.setdefault((r, (), ()), np.zeros((2, 2), complex))[j, j] = v[
                seen.index(r[-1])
            ]
    for m in blocks.values():
        np.testing.assert_allclose(m, m[0, 0] * np.eye(2), atol=2e-13, rtol=0)
    readings = measure(blocks)
    control = sum(measure(blocks, unread_copy=True).values())
    probs = []
    for r, v in readings.items():
        p = v[0, 0, 0]
        np.testing.assert_allclose(v, np.stack([p * np.eye(2)] * 2), atol=2e-13, rtol=0)
        if p > 1e-14:
            probs.append([list(r), float(p)])
    return dict(
        stops=[0, *stops],
        positive_histories=probs,
        unread_private_copy_success_X=float(control[1, 0, 0]),
    )


def read(mounted=False):
    chart = check_chart(mounted)
    receipt = json.loads(Path(__file__).with_name("echo.json").read_bytes())
    assert chart == receipt["level1"]
    panels = [panel(x) for x in [receipt["path"], *receipt["layouts"]]]
    short = histories(chart, [2, 3])
    assert any(
        r == [0, 16, 12] and abs(p - 0.25) < 1e-13
        for r, p in short["positive_histories"]
    )
    later = histories(chart, [2, 3, 4])
    free = histories(chart, [4])

    def p0(row):
        return sum(p for r, p in row["positive_histories"] if r[-1] == 0)

    assert abs(p0(later) - p0(free)) > 0.1
    return dict(
        level1=chart["manifest_sha256"],
        camera=receipt["camera_manifest"],
        surveys=panels,
        early=short,
        marked=later,
        terminal_only=free,
        at_zero_count_four=[p0(later), p0(free)],
    )


if __name__ == "__main__":
    cli(read, __file__)
