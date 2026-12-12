"""Two rounds of local electric responses compared with a common spherical cut."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective import (
    pilot,
)

HERE = Path(__file__).resolve().parent


def response(cols, n, graph, people):
    """Exact signed 3 by 3 blocks from the first two impulse responses."""
    faces = pilot.signs(cols)
    banks = {u: [tuple(sorted((u, v))) for v in sorted(graph[u])] for u in people}
    at = defaultdict(list)
    for i, bank in banks.items():
        assert len(bank) == 3
        for j, e in enumerate(bank):
            at[e].append((i, j, 1 if e[0] == i else -1))
    readings = defaultdict(lambda: [[Q(0)] * 9, [Q(0)] * 9])
    for edge, sources in at.items():
        assert len(faces[edge]) == 2
        for t, field in enumerate(pilot.direct(cols, n, {edge: 1}, 2)):
            if t == 0:
                assert all(len(faces[e]) == 2 for e, v in field.items() if v)
            for e, val in field.items():
                if not val:
                    continue
                for a, i, sa in sources:
                    for b, j, sb in at.get(e, ()):
                        if a == b or a in graph[b]:
                            continue
                        readings[a, b][t][3 * i + j] = val * sa * sb
    return banks, readings


def decide(people, readings):
    early = {v: set() for v in people}
    tied = {v: set() for v in people}
    low = [Q(1), Q(1)]
    for (a, b), data in list(readings.items()):
        for t, r in enumerate(data):
            assert all(sum(r[3 * i : 3 * i + 3]) == sum(r[i::3]) == 0 for i in range(3))
            assert r == [
                readings[b, a][t][3 * j + i] for i in range(3) for j in range(3)
            ]
        t = 0 if any(data[0]) else 1
        assert any(data[t])
        low[t] = min(low[t], max(map(abs, data[t])))
        (early, tied)[t][a].add(b)
    return early, tied, low


def broad(early, tied):
    """All unordered pairs of completely classified triples with nine cross ties."""
    near = {v: early[v] | tied[v] for v in early}

    def triangles(pool):
        for a in sorted(pool):
            targets = pool & near[a]
            for b in sorted(targets):
                if b <= a:
                    continue
                for c in sorted(targets & near[b]):
                    if b < c:
                        yield a, b, c

    def other(t):
        return set.intersection(*(tied[i] for i in t))

    @cache
    def incompatible(t):
        pool = other(t)
        for i in sorted(pool):
            for j in sorted(pool & tied[i]):
                w = tied[i] & early[j] & pool
                if w:
                    return (i, j, min(w))
        return None

    def reason(m, t):
        for u in (m, t):
            if sum(i in tied[j] for i, j in combinations(u, 2)) >= 2:
                return "internal", u
        for u in (m, t):
            for k in u:
                i, j = sorted(set(u) - {k})
                outside = (tied[i] & tied[j] & early[k]) - set(m + t)
                if outside:
                    return "seventh", (i, j, k, min(outside))
        for u in (m, t):
            new = incompatible(u)
            if new:
                return "additional_triple", u + new
        return "undecided", ()

    counts = Counter()
    examples = {}
    digest = sha256()
    for m in triangles(set(near)):
        for t in triangles(other(m)):
            if m[0] >= t[0]:
                continue
            key, proof = reason(m, t)
            counts[key] += 1
            row = [m, t, proof]
            examples.setdefault(key, row)
            digest.update(json.dumps([key, *row], separators=(",", ":")).encode())
    return dict(
        total=sum(counts.values()),
        counts=counts,
        examples=examples,
        undecided=counts["undecided"],
        digest=digest.hexdigest(),
    )


def bookings(graph, banks):
    digest = sha256()
    edges = sorted({e for bank in banks.values() for e in bank})
    for edge in edges:
        path, held, step = pilot.book(graph, edge)
        digest.update(
            json.dumps([edge, path, held, step[edge]], separators=(",", ":")).encode()
        )
    return dict(count=len(edges), digest=digest.hexdigest())


def arrangements(early, tied):
    for x, small in sorted(early.items()):
        for a, b in combinations(sorted(small), 2):
            if b not in tied[a]:
                continue
            other = tied[a] & tied[b] & tied[x]
            for y in sorted(v for v in other if v > x):
                for c, d in combinations(sorted(early[y] & other), 2):
                    if d in tied[c]:
                        yield (a, b, c, d, x, y)


def clear_channels(group, graph):
    """Select two of three currents per station with no overlapping participants."""
    for drop in product(*(sorted(graph[v]) for v in group)):
        use = [sorted(set(graph[v]) - {x}) for v, x in zip(group, drop, strict=True)]
        if len(set(group).union(*use)) == 3 * len(group):
            return use
    raise ValueError("no disjoint channels")


def fail(group, early, tied):
    for i, j, k in ((0, 1, 4), (2, 3, 5)):
        a, b, x = [group[p] for p in (i, j, k)]
        opposite = tied[a] & tied[b] & early[x]
        within = (
            (early[a] & early[b]) | (early[a] & tied[b]) | (tied[a] & early[b])
        ) & tied[x]
        for v in sorted(opposite | within):
            if v not in group:
                yield v, (i, j, k)


def pack(block):
    return [list(map(str, row)) for row in block]


def record(root=None):
    src, cols, n, depth, _, _, graph, parts, sites = pilot.geometry(root)
    people = sorted(
        k
        for k in sites
        if len(set(parts[k].values())) == graph.degree(k) == 3
        and max(depth[i] for i in parts[k].values()) <= 6
    )
    assert len(people) == 369
    banks, obs = response(cols, n, graph, people)
    early, tied, low = decide(people, obs)
    groups = sorted(arrangements(early, tied))
    cases = []
    for g in groups:
        options = []
        for v, tri in fail(g, early, tied):
            if any(v in graph[u] for u in g):
                continue
            try:
                chosen = clear_channels((*g, v), graph)
            except ValueError:
                continue
            options.append((v, tri, chosen))
        if not options:
            cases.append(dict(group=g, contradiction=None))
            continue
        v, tri, chosen = min(options)
        cases.append(
            dict(
                group=g,
                contradiction=v,
                triple=tri,
                alternatives=len(options),
                selected_peers=chosen,
            )
        )
    extra = next(t for t in cases if t["contradiction"])
    named = list(extra["group"]) + [extra["contradiction"]]
    contacts = sorted({e for u in named for e in banks[u]})
    examples = [dict(edge=e, launch=pilot.book(graph, e)[:2]) for e in contacts]
    obs = dict(obs)
    empty = [[Q(0)] * 9] * 2
    details = {
        str(i) + str(j): pack(obs.get((a, b), empty))
        for (i, a), (j, b) in combinations(enumerate(named), 2)
    }
    matrix = [
        "".join(
            "0" if a == b else "1" if b in early[a] else "2" if b in tied[a] else "-"
            for b in named
        )
        for a in named
    ]
    pairs = Counter()
    for a, b in combinations(people, 2):
        key = (
            "adjacent"
            if a in graph[b]
            else "first"
            if a in early[b]
            else "second"
            if a in tied[b]
            else "unclassified"
        )
        pairs[key] += 1
    digest = sha256()
    for a, b in sorted(obs):
        digest.update(
            json.dumps([a, b, pack(obs[a, b])], separators=(",", ":")).encode()
        )
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports=src["ports_sha256"],
        observer_zero=pilot.HOME,
        receiver_count=len(people),
        pairs=pairs,
        bookings=bookings(graph, banks),
        survey=broad(early, tied),
        minimum=list(map(str, low)),
        reading_digest=digest.hexdigest(),
        identified=len(cases),
        with_contradiction=sum(bool(t["contradiction"]) for t in cases),
        cases=cases,
        example=dict(
            owners=named,
            banks=[banks[u] for u in named],
            preparations=examples,
            timing=matrix,
            readings=details,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2))
