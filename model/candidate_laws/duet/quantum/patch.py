"""Compose Duet observers on a conditional four-payment history. See PATCH.md."""

from collections import defaultdict
from itertools import product
import json
from math import exp, fsum
from pathlib import Path
from typing import NamedTuple

import numpy as np

from .. import candidate as duet
from ..openwave.histories import distances
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
PATH = (6, 0, 1, 2, 3)
EDGES = tuple(zip(PATH, PATH[1:]))
P = exp(-(3 - duet.GAMMA) / 16)
Q = P * exp(-1 / 32)


class Report(NamedTuple):
    # Directed edge occurs once. All loads, seam readings and receiving
    # opening prices are fixed. Each tick is the count AFTER this question.
    edge: tuple
    stock: int
    send_ready: int
    receive_ready: int
    sender_tick: int
    receiver_tick: int
    paid: int


def weight(stock, ready):
    p = Q if stock else P
    return p if ready else 1 - p


def offers(edge, stock, tick):
    for a, b in product(range(2), repeat=2):
        yield Report(edge, stock, a, b, tick + a, b, stock * a * b)


def cell(home):
    """Two exposed reports and the home clock. Price only this home's answers."""
    table = {}
    opening = [(1, 0)] if home == 0 else product(range(2), repeat=2)
    for stock, tick in opening:
        for x in offers(EDGES[home], stock, tick):
            for y in offers(EDGES[home + 1], x.paid, x.receiver_tick):
                table[x, y, (y.sender_tick,)] = (
                    weight(0, x.receive_ready) * weight(x.paid, y.send_ready)
                )
    return table


def join(left, right):
    """Match the full common report, then sum it out exactly once."""
    table = defaultdict(float)
    for (x, y, a), w in left.items():
        for (shared, z, b), v in right.items():
            if shared == y:
                table[x, z, a + b] += w * v
    return table


def close(table):
    # Only the two outside replies are still unweighted.
    return {key: w * weight(1, key[0].send_ready) * weight(0, key[1].receive_ready)
            for key, w in table.items()}


def native(graph, settings, bits):
    law = duet.ExponentialRepair(np.ones(20, int), *graph)
    law.reserve2.fill(6)
    law.reserve2[6] += 1
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    ticks = [0] * 20
    reports, probability = [], 1.
    for j, (edge, op) in enumerate(zip(EDGES, settings, strict=True)):
        u, v = edge
        replies = [dict(answer=("wait", "ready")[bit]) for bit in bits[2*j:2*j+2]]
        row, readings = law.compare(op, recorded_choices=replies)
        homes = law.actors(op)
        assert row["kind"] == "reserve" and homes[op.choice] == u
        ready = {}
        for h, answer in zip(homes, readings, strict=True):
            assert answer["home"] == h and answer["kind"] == "readiness"
            ready[h] = int(answer["answer"] == "ready")
            ticks[h] += ready[h]
            probability *= answer["probabilities"][1 - ready[h]]
        before, after = (dict(zip(homes, row[k]["reserve2"])) for k in ("before", "after"))
        paid = int(row["outcome"] == "transferred")
        assert before[v] == 6 and before[u] in (6, 7)
        assert after == {u: before[u] - paid, v: 6 + paid}
        reports.append(Report(edge, before[u] - 6, ready[u], ready[v], ticks[u], ticks[v], paid))
    return reports, tuple(ticks[:3]), probability


def pool(streams, members):
    """Audit the original copies before collapsing shared events by key."""
    book = {}
    for home in members:
        if [r.edge for r in streams[home]] != [e for e in EDGES if home in e]:
            raise ValueError("Missing or duplicated original report")
        for r in streams[home]:
            if book.setdefault(r.edge, r) != r:
                raise ValueError("Mismatched report")
    return book


def interface(streams, n):
    book = pool(streams, range(n))
    clocks = []
    for home in range(n):
        incoming, outgoing = streams[home]
        assert incoming.receiver_tick == incoming.receive_ready
        assert incoming.paid == outgoing.stock
        ticks = incoming.receiver_tick + outgoing.send_ready
        assert ticks == outgoing.sender_tick
        clocks.append(ticks)
    exposed = [e for e in book if sum(h in range(n) for h in e) == 1]
    assert set(exposed) == {EDGES[0], EDGES[n]}
    return book[EDGES[0]], book[EDGES[n]], tuple(clocks)


def delivery(graph, reports, streams):
    peers = [[] for _ in range(20)]
    for u, v in graph[0].pair.tolist():
        peers[u].append(v)
        peers[v].append(u)
    d = distances(peers)
    # An origin can have an empty list. Keep its identity through delivery.
    pages = [{(h, stream)} for h, stream in streams.items()]
    sizes = []
    for version in range(6):
        pair, overlap = pages[0] | pages[1], pages[1] | pages[2]
        triple = pair | pages[2]
        assert triple == pages[0] | overlap
        assert pages[1] <= pair & overlap
        for group, page in [((0, 1), pair), ((1, 2), overlap), ((0, 1, 2), triple)]:
            origins = {i for i in streams if min(d[h][i] for h in group) <= version}
            assert page == {(i, streams[i]) for i in origins}
            assert pool(dict(page), origins) == {r.edge: r for r in reports if origins.intersection(r.edge)}
        sizes.append([len(pair), len(overlap), len(triple)])
        pages = [page.union(*(pages[j] for j in peers[h])) for h, page in enumerate(pages)]
    assert sizes[-1] == [20, 20, 20]
    x, y = streams[1]
    controls = {"removed": (y,), "duplicate": (x, x, y),
                "changed_tick": (x._replace(receiver_tick=x.receiver_tick + 1), y)}
    for bad in controls.values():
        try:
            pool({**streams, 1: bad}, (0, 1))
        except ValueError:
            continue
        raise AssertionError("A broken history passed")
    return dict(origins_per_version=sizes, rejected=list(controls),
                example=[dict(r._asdict(), edge=list(r.edge)) for r in reports])


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    assert duet.MINIMUM2 == 6 and duet.BETA == 1 / 16
    graph = duet.graph()
    settings = [duet.Opportunity("reserve", graph[0].pair.tolist().index(sorted(e)), int(e[0] > e[1]))
                for e in EDGES]
    direct = {n: defaultdict(float) for n in (2, 3)}
    doubled = doubled_paid = 0.
    for bits in product(range(2), repeat=8):
        reports, clocks, w = native(graph, settings, bits)
        assert w > 0
        streams = {h: tuple(r for r in reports if h in r.edge) for h in range(20)}
        for n, table in direct.items():
            key = interface(streams, n)
            assert key == (reports[0], reports[n], clocks[:n])
            table[key] += w
        # Wrongly price the 0–1 detector pair twice, once per endpoint copy.
        r = reports[1]
        wrong = w * weight(r.stock, r.send_ready) * weight(0, r.receive_ready)
        doubled += wrong
        doubled_paid += wrong * reports[-1].paid
        if bits == (1, 1, 1, 1, 1, 0, 1, 1):
            audit = delivery(graph, reports, streams)
    a, b, c = map(cell, (0, 1, 2))
    ab = join(a, b)
    receipt = {}
    for name, n, law in (("01", 2, close(ab)), ("(01)2", 3, close(join(ab, c))),
                         ("0(12)", 3, close(join(a, join(b, c))))):
        assert law.keys() == direct[n].keys() and abs(fsum(law.values()) - 1) < 1e-12
        assert max(abs(p - direct[n][key]) for key, p in law.items()) < 1e-12
        paid = fsum(p for (_, out, _), p in law.items() if out.paid)
        assert abs(paid - (P * Q) ** (n + 1)) < 1e-12
        receipt[name] = dict(joint_bins=len(law), paid=paid)
    assert doubled < .95 and abs(doubled_paid / doubled - receipt["(01)2"]["paid"]) > .01
    return dict(histories=256, groups=receipt, delivery=audit, double_count_mass=doubled,
                double_count_paid_if_renormalized=doubled_paid / doubled)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Patch receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
