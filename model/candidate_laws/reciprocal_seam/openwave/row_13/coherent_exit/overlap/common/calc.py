"""Restrict two bookings by a common vector of free phases."""

import tempfile
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import networkx as nx

from ..pairs import Calendar, cases, change, compile_check, second, separated
from ..routes import (
    Meter,
    adjacency,
    exact,
    regroup_index,
    require,
    sharp_words,
    source,
)


def hard(g, buf, words):
    maps = regroup_index(words)
    graph = adjacency(words)
    for b, qs in separated(g, buf):
        if len(qs) <= 54:
            continue
        groups = defaultdict(dict)
        for q in qs:
            for k, z in maps[q]:
                groups[k][z] = q
        for k, h in groups.items():
            if len(h) <= 54:
                continue
            try:
                exact(dict.fromkeys(h, 7000), graph)
            except ValueError:
                yield b, k, h


def routes(steps, b, h, record=None):
    valid = {q: i for i, q in h.items()}
    target = set(b)
    ans = {i: set() for i in h}
    for step, (u, cap, key, rows) in enumerate(steps):
        occ = {x // 3: (0, 1, -3)[x % 3] for x in key}
        probe = key[-1] // 3
        diff = set(occ) ^ target
        pending = 0
        for s in diff:
            pending |= 1 << s
        options = []
        for row in rows:
            a, c, v, *z = row
            if ((a in occ) != (c in target)) or ((c in occ) != (a in target)):
                continue
            if (a == probe) != (c == b[-1]) or (c == probe) != (a == b[-1]):
                continue
            options.append(((1 << a) + (1 << c), a, c, v, z))
        if probe != b[-1]:
            pending |= (1 << probe) | (1 << b[-1])

        def leaf(options, needs, occ, left, v, path):
            if needs:
                p = needs & -needs
                for mask, a, c, w, z in options:
                    if not p & mask:
                        continue
                    tail = [row for row in options if not row[0] & mask]
                    new = change(occ, [(a, c)], probe)[0]
                    leaf(
                        tail,
                        needs & ~mask,
                        new,
                        left - w,
                        [x + y for x, y in zip(v, z)],
                        path + [(a, c)],
                    )
                return
            if left + sum(map(abs, v)) >= 0:
                q = tuple(occ[i] for i in b[:9])
                if q in valid:
                    ans[valid[q]].add((-left, *v))
                    if record is not None:
                        record(valid[q], step, path, (-left, *v))
            for j, (mask, a, c, w, z) in enumerate(options):
                tail = [row for row in options[j + 1 :] if not row[0] & mask]
                new = change(occ, [(a, c)], probe)[0]
                leaf(
                    tail,
                    0,
                    new,
                    left - w,
                    [x + y for x, y in zip(v, z)],
                    path + [(a, c)],
                )

        leaf(options, pending, occ, cap, [0] * 26, [])
    return {i: vs for i, vs in ans.items() if vs}


def conflict(a, b):
    for x in a:
        for y in b:
            if all(
                k * x[0] + j * y[0]
                <= sum(abs(k * p + j * q) for p, q in zip(x[1:], y[1:]))
                for k, j in ((1, 1), (2, 1), (1, 2), (1, 3), (3, 1))
            ):
                return False
    return True


def neutral():
    data, g = source()
    m = Meter(g)
    steps = list(cases(g, m, data["neutral"], Calendar(g, m), (None,)))
    words = list(sharp_words(0))
    graph = adjacency(words)
    with tempfile.TemporaryDirectory() as root:
        executable = Path(root) / "match"
        compile_check(executable)
        _, buf = second(executable, steps)
    records = []

    @lru_cache(None)
    def certify(s):
        return exact(dict.fromkeys(s, 7000), graph)

    for b, k, h in sorted(hard(g, buf, words)):
        ans = routes(steps, b, h)
        require(set(ans) == set(h), "direct matching lost a word")
        tight = {
            i: vs
            for i, vs in ans.items()
            if all(x[0] + sum(map(abs, x[1:])) > 0 for x in vs)
        }
        edges = [
            (i, j)
            for i, j in combinations(sorted(tight), 2)
            if conflict(tight[i], tight[j])
        ]
        drop = nx.Graph()
        drop.add_nodes_from(sorted(h))
        drop.add_edges_from(edges)
        candidates = list(nx.find_cliques(nx.complement(drop)))
        local = [tuple(sorted(a)) for a in candidates if len(a) > 54]
        rounds = max((certify(a) for a in local), default=0)
        records.append(
            dict(
                placement=b,
                partition=k,
                original=len(h),
                conflicts=edges,
                maximal=len(candidates),
                large=len(local),
                most_updates=rounds,
            )
        )
    require(len(records) == 21, "neutral exceptions")
    return records
