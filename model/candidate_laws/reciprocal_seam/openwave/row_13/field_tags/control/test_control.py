"""Independently recover contacts, tags and prices from the sphere's bit masks."""

from itertools import permutations

import numpy as np
import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit import support
from model.candidate_laws.reciprocal_seam.openwave.row_13.field_tags.control import (
    study,
)


def test_controls():
    _, g = support.source()
    report = study.run()
    assert (report["controls"], report["positive_first"]) == (92, 1)
    edges = sorted(g.edges)
    d = np.zeros((80, len(edges)))
    for j, (a, b) in enumerate(edges):
        d[a, j], d[b, j] = 1, -1
    for field, escape, size in [("nearest", [13, 10], 2), ("positive", [32, 70], 3)]:
        r = report[field]
        assert r["escape"] == escape and r["changed"] == size
        weak = [a for a, b, c in r["groups"]]
        tips = [v for _, b, c in r["groups"] for v in (b, c)]
        occupied = set(weak[:2] + tips)
        assert len(occupied) == 8
        assert [[v, w] for v in weak[:2] for w in g[v] if w not in occupied] == r[
            "openings"
        ]
        valid = [
            p
            for p in permutations([*weak, 19], 3)
            if all(
                nx.is_connected(g.subgraph((v, b, c)))
                for v, (_, b, c) in zip(p, r["groups"], strict=True)
            )
        ]
        assert valid == [tuple(weak)]
        core = set(weak + tips)
        assert nx.is_connected(g.subgraph(core))
        assert g.has_edge(*escape) and escape[1] not in core | {19}
        after = (core - {escape[0]}) | {escape[1]}
        assert (
            sorted(sorted(t) for t in nx.connected_components(g.subgraph(after)))
            == r["split"]
        )
        assert len(r["split"]) > 1
        q = np.zeros(80)
        q[tips] = 1
        q[weak[:2]] = -3
        e = np.linalg.lstsq(d, q, rcond=None)[0]
        assert abs(e @ e / 18 - r["work"]) < 1e-11
        moves = []
        for j, (a, b) in enumerate(edges):
            y = q.copy()
            y[a], y[b] = y[b], y[a]
            shifted = e.copy()
            shifted[j] += y[a] - q[a]
            assert np.max(np.abs(d @ shifted - y)) < 1e-11
            if [a, b] == sorted(escape):
                assert np.array_equal(e, shifted)
            if q[a] != q[b]:
                moves.append(((shifted @ shifted - e @ e) / 18, [a, b]))
        delta, contact = min(moves)
        assert contact == r["first_contact"] and abs(delta - r["first_unequal"]) < 1e-11
        assert (delta > 0) == (field == "positive")
