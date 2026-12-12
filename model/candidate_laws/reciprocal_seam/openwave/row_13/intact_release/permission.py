"""Withhold the second region's permission at fixed initial readings."""

from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx

from ..radiation_exchange.match import Q, c, families, repair_terms, turn

PARENT = Path(__file__).resolve().parents[1] / "radiation_exchange" / "match.json"


def shortest(table, target):
    # Compare addresses selected once, before seeing any replies.
    slots = range(len(c.PATH))
    labels = [target.get(i, 0) for i in range(len(table))]
    for n in range(11):
        possible = []
        for positions in combinations(slots, n):
            answers = {}
            for row, label in zip(table, labels, strict=True):
                reply = tuple(row[j] for j in positions)
                if answers.setdefault(reply, label) != label:
                    break
            else:
                possible.append(
                    dict(
                        holders=[c.PATH[j] for j in positions],
                        accept=[
                            dict(reply=list(k), donor=v)
                            for k, v in sorted(answers.items())
                            if v
                        ],
                    )
                )
        if possible:
            return dict(minimum=n, settings=len(possible), first=possible[0])
    return None


def trial(archive=False):
    m, bank = families(archive)
    a = bank["14_neutral"]
    proof = json.loads(PARENT.read_bytes())
    routes = {row["index"]: row for row in proof["records"]}
    labels = {
        i: row["right"][1]
        for row in proof["pairs"]["14_neutral"]
        if row["work18"] == 0
        for i in row["both"]
    }
    assert len(labels) == len(routes) == 6
    stock = [c.word(k, 0) for k in c.KEYS]
    assert all(x[-1] == 4 for x in stock)
    charges = [tuple(Q[k] for k in x[:10]) for x in stock]
    assert charges == [tuple(map(int, r)) for r in a[:, c.PATH]]
    assert len(charges) == 810
    occupied = [tuple(int(x != 0) for x in row[:10]) for row in stock]
    combined = [
        tuple(q if q else 2 * o for q, o in zip(v, t, strict=True))
        for v, t in zip(charges, occupied, strict=True)
    ]
    reads = {
        k: shortest(t, labels)
        for k, t in (
            ("charge", charges),
            ("occupied", occupied),
            ("combined", combined),
        )
    }
    reads["identify"] = shortest(combined, {k: k for k in labels})
    assert shortest(charges, {k: k for k in labels}) is None
    assert reads["occupied"] is None
    alias = {}
    for i in labels:
        alias[i] = [j for j, x in enumerate(charges) if x == charges[i]]
        assert all(labels.get(j) == labels[i] for j in alias[i])
    edges = sorted(tuple(sorted(e)) for e in m.graph.edges)
    assert len(edges) == 105
    evidence = []
    for i, route in sorted(routes.items()):
        state = [0] * 80
        for j, x in zip((*c.PATH, c.PROBE), stock[i], strict=True):
            state[j] = int(x)
        assert [Q[x] for x in state] == a[i].tolist()
        # Test every possible next contact. The quiet response is independent
        # of the incoming flux and returns the exact input.
        for x, y in edges:
            for u, v in [(x, y), (y, x)]:
                (r,) = repair_terms(state[u], state[v], 7)
                assert (r.left, r.right, r.flux, r.amplitude, r.collar) == (
                    state[u],
                    state[v],
                    7,
                    1,
                    None,
                )
        values = []
        for receiver, donor in product([0, 1], repeat=2):
            live = [h for h, x in enumerate((receiver, donor)) if x]
            changes = [tuple(sorted(e)) for h in live for e in route["routes"][h]]
            s = state.copy()
            f = dict.fromkeys(edges, 0)
            net = turn(s, changes, f)
            if live:
                check = route["changes"][sum((1 << h) for h in live) - 1]
                assert sorted([u, v, int(x)] for (u, v), x in net.items()) == sorted(
                    check["shifts"]
                )
                assert [s[j] for j in check["sites"]] == check["end"]
            # Signed shifts and the local responses must agree independently.
            delta = [int(Q[x] - Q[y]) for x, y in zip(s, state, strict=True)]
            div = [0] * 80
            for (u, v), t in net.items():
                div[u] += int(t)
                div[v] -= int(t)
            assert div == delta
            assert delta[11] == 4 * receiver and delta[38] == 3 * donor
            # Reprice from a grounded solve, not from the sign of the bit.
            q = a[i]
            work = int((q + delta) @ m.exact @ (q + delta) - q @ m.exact @ q)
            assert work == m.den * (receiver - donor)
            values.append([delta[11], delta[38], work // m.den])
        assert len({tuple(r) for r in values}) == 4
        evidence.append(
            dict(
                index=i,
                donor=labels[i],
                charge_alias=alias[i],
                upper_before=[j for j, x in enumerate(state) if x == 4],
                controls=values,
            )
        )
    # The tag at 38 is a control choice only. This compares the reach of a
    # single newly committed record using ordinary neighbour union.
    seen = {38}
    path = [False]
    for _ in range(4):
        seen |= {y for x in seen for y in m.graph[x]}
        path.append(11 in seen)
    assert path == [False] * 4 + [True]
    route = nx.shortest_path(m.graph, 38, 11)
    assert len(route) == 5
    strict = sorted({t.flux for t in repair_terms(6, 0)})
    assert strict == [0, 3]
    return dict(
        input_sha256=sha256(PARENT.read_bytes()).hexdigest(),
        readers=reads,
        launch_count=len(charges),
        different_charge_words=len(set(charges)),
        evidence=evidence,
        oriented_quiet_checks=2 * len(edges) * len(evidence),
        permission_path=list(map(int, route)),
        knows_permission=path,
        strict=strict,
    )
