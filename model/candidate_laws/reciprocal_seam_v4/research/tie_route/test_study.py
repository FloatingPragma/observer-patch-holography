"""Independently retain every link with exact integer amplitudes."""

from fractions import Fraction as F
from itertools import combinations, pairwise
import json

import networkx as nx

from .study import (
    ARMS,
    CHORD,
    OUT,
    READERS,
    corrected_reading,
    later,
    links,
    opening,
    run,
    setup,
    swap,
    visit,
)


def test_replay():
    assert run() == json.loads(OUT.read_bytes())


def test_response_and_minimal_reversal():
    offers = setup()["loop"]
    v = opening(-1)
    for _, i, j in offers * 4:
        v = visit(v, i, j)
    future = later(offers)
    assert len(future) == 5
    assert corrected_reading(v, future) == 1
    # No shorter subsequence of this same downstream reversal suffices.
    for n in range(len(future)):
        for sub in combinations(future, n):
            assert corrected_reading(v, sub) < 1
    assert corrected_reading(v, future, copy=True) == 15 / 16
    assert corrected_reading(v, future, forward=True) == 15 / 16


def test_exact_links_and_terminal_readings():
    record = json.loads(OUT.read_bytes())
    offers = setup()["loop"]
    edges = sorted(
        {(i, j) for _, i, j in offers}
        | {tuple(sorted(e)) for arm in ARMS for e in pairwise(arm)}
    )
    chord = edges.index(CHORD)

    def push(f, i, j, units):
        out = list(f)
        out[edges.index(tuple(sorted((i, j))))] += units if i < j else -units
        return tuple(out)

    home = (0,) * len(edges)
    for arm in ARMS:
        for i, j in pairwise(arm):
            home = push(home, i, j, 1)

    def step(amp, i, j, sign=1):
        out = {}

        def add(key, r, s):
            x, y = out.get(key, (0, 0))
            out[key] = x + r, y + s

        for key, (r, s) in amp.items():
            c, u, f = key
            if (i in (c, u)) == (j in (c, u)):
                add(key, 2 * r, 2 * s)
                continue
            add(key, r + sign * s, s - sign * r)
            target = j if i in (c, u) else i
            dest = (target, u, push(f, c, target, 3)) if c in (i, j) else (c, target, f)
            add(dest, r - sign * s, s + sign * r)
        return {k: a for k, a in out.items() if a != (0, 0)}

    def verify(amp, reader, copy=False):
        total = sum(r * r + s * s for r, s in amp.values())
        cross = 0
        for (c, u, f), (r, s) in amp.items():
            assert (f[chord] + 1) % 3 == 0
            m = (f[chord] + 1) // 3
            assert list(f) == [links(c, m).get(e, 0) for e in edges]
            charge = [0] * 80
            for (i, j), x in zip(edges, f, strict=True):
                charge[i] += x
                charge[j] -= x
            assert charge[c] == -3 and all(charge[p[0]] == 1 for p in ARMS)
            assert sum(map(abs, charge)) == 6
            g = f
            for i, j in pairwise(nx.shortest_path(READERS[reader], c, u)):
                g = push(g, i, j, 3)
            assert swap(c, u, m, reader) == (u, c, (g[chord] + 1) // 3)
            if not copy or f[chord] == g[chord]:
                x, y = amp.get((u, c, g), (0, 0))
                cross += r * x + s * y
        return F(total - cross, 2 * total)

    for name, phase in (("strict", -1), ("even_control", 1)):
        amp = {(0, 3, home): (1, 0), (3, 0, push(home, 0, 3, 3)): (phase, 0)}
        for n, row in enumerate(record["records"]["loop"][name]):
            if n:
                for _, i, j in offers:
                    amp = step(amp, i, j)
            assert sum(r * r + s * s for r, s in amp.values()) == 2 * 4 ** (10 * n)
            for reader in READERS:
                assert [verify(amp, reader, c) for c in (False, True)] == row["odd"][
                    reader
                ]
        for control, sgn in (("undo", -1), ("extra_forward", 1)):
            results = []
            for copy in (False, True):
                groups = {}
                for k, a in amp.items():
                    groups.setdefault(k[2][chord] if copy else 0, {})[k] = a
                average = F(0)
                for v in groups.values():
                    weight = F(sum(r * r + s * s for r, s in v.values()), 2 * 4**40)
                    for i, j in reversed(later(offers)):
                        v = step(v, i, j, -1)
                    v = step(v, 28, 66, sgn)
                    for i, j in later(offers):
                        v = step(v, i, j)
                    average += weight * verify(v, "via_18")
                results.append(average)
            assert results == record["corrected_odd_pass_4"][name][control]
