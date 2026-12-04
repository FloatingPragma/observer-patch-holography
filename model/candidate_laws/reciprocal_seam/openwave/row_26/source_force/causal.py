"""Compare a causal interval both exterior observers can reconstruct."""

from collections import Counter
from hashlib import sha256
import json

import networkx as nx

from ..rim_capacity.acquire import (
    GUARD,
    OUTSIDE,
    mounted_rows,
    enrolled_graph,
    load,
    inventory,
    relay,
    require,
)

STATIONS = (1597173345, 1597173359)


def paired_interval(row, owners, guard, parked):
    book = dict(zip(owners, (0, 6, 0, guard, 6, 4), strict=True))
    native = enrolled_graph(row)

    def peers(a):
        return {
            k: b
            for k, b in native(a).items()
            if not (parked and {a, b} == {GUARD, OUTSIDE[0]})
        }

    def prepared(a):
        links, r = row(a)
        if a in book:
            r = r.copy()
            r[0] = load(book[a])
        return links, r

    published = []
    histories = []
    reports = []
    for h in STATIONS:
        chart = inventory(h, peers, stop=8)
        journal, successors, count, _ = relay(
            h, chart, prepared, peers, lambda a, b: 0, stop=8
        )
        dag = nx.DiGraph(successors)
        require(
            len(dag) == count and nx.is_directed_acyclic_graph(dag),
            "Incomplete recorded history",
        )
        histories.append(dag)
        reports.append(list(journal[GUARD]))
        published.append({q: journal[q][2] for q in book if q in journal})
        require(
            GUARD in published[-1]
            and all(z == load(book[q]) for q, z in published[-1].items()),
            "Lost source readout",
        )
    common = set(histories[0]) & set(histories[1])
    g = histories[0].subgraph(common)
    h = histories[1].subgraph(common)
    require(set(g.edges) == set(h.edges), "Witnesses dispute a dependency")
    require(
        all(
            p in common
            for v in common
            for dag in histories
            for p in dag.predecessors(v)
        ),
        "Lost preceding event from common past",
    )
    closure = nx.transitive_closure_dag(g)
    start, end = (GUARD, 0), (OUTSIDE[0], 6)
    inside = set(closure.successors(start)) & set(closure.predecessors(end))
    intervals = Counter()
    partial = closure.subgraph(inside | {start, end})
    for a, b in partial.edges:
        intervals[len(set(partial.successors(a)) & set(partial.predecessors(b)))] += 1
    encoded = json.dumps(sorted(closure.edges), separators=(",", ":")).encode()
    return dict(
        shared_events=len(common),
        shared_ordered_pairs=len(closure.edges),
        order_sha256=sha256(encoded).hexdigest(),
        shared_interval_interior=len(inside),
        interval_ordered_pairs=len(partial.subgraph(inside).edges),
        interval_layer_counts=dict(sorted(intervals.items())),
        guard_reports=reports,
        accessible_source_loads=published,
    )


def read(archive, owners):
    cuts = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        ordinary = paired_interval(row, owners, 4, False)
        held = paired_interval(row, owners, 0, False)
        parked = paired_interval(row, owners, 0, True)
        require(
            ordinary["order_sha256"] == held["order_sha256"] != parked["order_sha256"]
            and (
                ordinary["shared_interval_interior"],
                held["shared_interval_interior"],
                parked["shared_interval_interior"],
            )
            == (40, 40, 10),
            "Changed shared interval or closed-contact control",
        )
        cuts.append(dict(ordinary=ordinary, held=held, parked=parked))
    require(cuts[0] == cuts[1], "Nested shared-order readings differ")
    return dict(
        observers=STATIONS,
        interval_endpoints=[(GUARD, 0), (OUTSIDE[0], 6)],
        capture_versions=[8, 8],
        report_columns=[
            "first retained version",
            "local ingress port",
            "reported home load",
        ],
        **cuts[0],
    )
