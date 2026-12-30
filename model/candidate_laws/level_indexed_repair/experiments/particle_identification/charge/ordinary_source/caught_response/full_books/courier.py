"""Deliver 1574's retained clock marks to Ada, against a matched local refill at 1569."""

from collections import deque
import ctypes
import numpy as np


def route(base, seen):
    start, end = 1569, 0
    excluded = set(seen) | {1574, base.a.bea, *map(int, base.near[base.a.bea])}
    excluded -= {start, end}
    stack = deque([start])
    parent = {start: None}
    while stack:
        u = stack.popleft()
        if u == end:
            break
        for raw in base.near[u]:
            v = int(raw)
            if v in parent or v in excluded or v == base.a.sink or not base.a.active[v]:
                continue
            parent[v] = u
            stack.append(v)
    path = [end]
    while path[-1] != start:
        path.append(parent[path[-1]])
    path = path[::-1]
    assert path[1] not in seen and len(path) == len(set(path))
    return path


def report(held, path, send, reserve, native, View, FIELDS):
    b = reserve(held, {u: 3 for u in [1574, *path[:-1]]})
    view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
    before = b.credit + b.debit
    opening = {str(u): [int(b.known[u, 0]), int(b.known[u, 1])] for u in [1574, *path]}
    actions = []

    def command(seq):
        data = np.asarray(seq, dtype=np.int32)
        assert (
            native().mounted(
                ctypes.byref(view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                data.ctypes.data,
                len(data),
            )
            == 0
        )

    def fund(u):
        command([-u - 1, 1])
        actions.append(["grant", u])

    def turn(u):
        if b.stock[u] < 2:
            fund(u)
        command([u])
        v = int(b.near[u, int(b.words(u)[-1]) % 8])
        actions.append(["paid", u, v])
        return v

    assert turn(1574) == 1573
    if send:
        assert turn(1574) == 1569
    else:
        fund(1569)
    delivered = []
    for u, v in zip(path, path[1:]):
        for _ in range(3):
            dst = turn(u)
            assert dst != b.a.bea
            if dst == v:
                break
            assert dst != 0
        assert dst == v
        delivered.append(
            [
                u,
                v,
                int(b.debit[u]),
                int(b.credit[v]),
                *map(int, b.known[u]),
                *map(int, b.known[v]),
            ]
        )
    assert (
        b.credit[0] == held.credit[0] + 1 and b.credit[b.a.bea] == held.credit[b.a.bea]
    )
    rows = {
        str(int(u)): b.words(int(u))[before[u] :].tobytes().hex()
        for u in np.flatnonzero(b.credit + b.debit != before)
    }
    last = next(x for x in reversed(list(b.journal(0))) if x["kind"] == "credit")
    assert last["latestForeignCredit"] == b.known[0, 1]
    return dict(
        actions=actions, pages=rows, relays=delivered, preMarks=opening, receipt=last
    )
