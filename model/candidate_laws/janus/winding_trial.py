"""Run Janus. Give the readers only collections with their delivered pages."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json

from . import law, network
from .fields import readings as rd, winding as w


def command(book):
    return w.commands(p for seal in book.values() for p in seal[0])


def flip(start, h, k):
    p, slots = start[h]
    q, u = slots[k]
    replacement = p, slots[:k] + ((q, rd.OPP[u]),) + slots[k + 1 :]
    return start[:h] + (replacement,) + start[h + 1 :]


def experiment(level, start):
    pages, logs, _, versions = law.run(level, start)
    for order in (1, 2):
        other, books, _, ticks = law.run(level, start, order)
        assert (other, books, ticks) == (pages, logs, versions)
    assert all(
        t == list(range(1, 4 + len(log))) for log, t in zip(logs, versions, strict=True)
    )
    assert all(book[-1] == logs[0][-1] for book in logs)
    return network.digest(pages, logs), logs


def coverage(logs):
    seals = logs[0][-1]
    loops = w.faces(rd.decode([seals[i] for i in range(len(seals))]))
    rows = [[command(book) for book in layer] for layer in zip(*logs, strict=True)]
    totals = Counter()
    data = []
    for k, (a, b) in enumerate(zip(rows[:-1], rows[1:], strict=True), 4):
        for loop in loops:
            try:
                first, last = (w.degree(tuple(row[h] for h in loop)) for row in (a, b))
                currents = w.walls(loop, a, b)
            except w.ContourZero:
                totals["contour_zero"] += 1
                data.append([k, loop, None])
                continue
            assert first - last == sum(currents)
            n = sum(bool(c) for c in currents)
            totals["balanced"] += 1
            totals["multiple"] += int(n > 1)
            totals["unchanged_with_flux"] += int(
                bool(first) and first == last and n > 0
            )
            totals["unchanged_nonzero"] += int(bool(first) and first == last)
            totals["active"] += int(bool(n))
            data.append([k, loop, first, last, currents])
    return dict(
        corners=len(loops),
        summary=dict(totals),
        sha256=sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest(),
    )


def forecast_inputs(books):
    # Unknown homes use the first page itself as a temporary name.
    seals = {}
    for h in w.PATCH:
        for i, s in books[h].items():
            assert seals.setdefault(i, s) == s
    assert len(seals) == 18
    authors = {i: s[0] for i, s in seals.items()}
    heads = {seq[0] for seq in authors.values()}
    graph = {i: set() for i in authors}
    for i, (own, inbox) in seals.items():
        for k, seq in enumerate(inbox, 1):
            t = len(seq)
            if seq[0] in heads:
                (j,) = [
                    j
                    for j, (other, back) in seals.items()
                    if i != j and other[:t] == seq and back[t - 1] == own[:k]
                ]
            else:
                j = seq[0]
                old = authors.get(j, ())
                assert old[:t] == seq[: len(old)]
                if len(old) < t:
                    authors[j] = seq
            graph[i].add(j)
            graph.setdefault(j, set()).add(i)
    assert len(graph) == 20
    a, b = graph.keys() - seals.keys()
    assert len(graph[a]) == len(graph[b]) == 2
    graph[a].add(b)
    graph[b].add(a)
    assert all(len(n) == 3 for n in graph.values())
    (missing,) = [i for i in (a, b) if len(authors[i]) == 2]
    assert sum(map(len, authors.values())) == 59
    p = authors[missing][-1]
    tag = p.q if p.w == 1 else rd.OPP[p.q]
    options = set()
    for q, u in product(range(12), repeat=2):
        x = 1 if u in rd.NEAR[tag] else -1
        y = 1 if u in rd.NEAR[q] else -1
        options.add(law.Page(x, q, y, x * y))
    layers = [{h: set(books[h]) for h in w.PATCH}]
    for _ in range(2):
        layers.append(
            {
                h: group.union(*(graph[i] for i in group))
                for h, group in layers[-1].items()
            }
        )
    for page in sorted(options):
        complete = authors | {missing: tuple(authors[missing]) + (page,)}
        yield page, [
            {
                h: w.commands(p for i in group for p in complete[i])
                for h, group in layer.items()
            }
            for layer in layers
        ]


def predicted(rows):
    a, b, c = rows
    counts = []
    currents = []
    for loop in w.LOOPS:
        for step in (b, c):
            (only,) = set(w.fans(tuple(step[h] for h in loop)))
            counts.append(list(only))
        currents.extend([w.walls(loop, a, b), w.walls(loop, b, c)])
    return dict(counts=counts, currents=currents)


def forecast(books):
    possible = list(forecast_inputs(books))
    assert len(possible) == 44
    answer = predicted(possible[0][1])
    assert all(predicted(rows) == answer for page, rows in possible)
    return dict(options=len(possible), **answer), possible


def compare(logs):
    result, options = forecast({h: logs[h][2] for h in w.PATCH})
    received = [{h: command(logs[h][k]) for h in w.PATCH} for k in (2, 3, 4)]
    assert predicted(received) == {key: result[key] for key in ("counts", "currents")}
    last = logs[0][-1][19][0][2]
    assert (last, received) in options
    return result, received


def transport(a, b):
    asynchronous = []
    proofs = []
    for k, loop in enumerate(w.LOOPS):
        different = []
        for mask in range(32):
            row = tuple((b if mask >> j & 1 else a)[h] for j, h in enumerate(loop))
            counts = w.fans(row)
            if len(set(counts)) > 1:
                different.append(mask)
            assert all(p - n == 1 - 2 * k for p, n in counts)
        asynchronous.append(different)
        # One triangle fails the orientation condition. Test it separately.
        n, t = w.track(loop, a, b, 1 - 2 * k, omit=(2, 8, 5) if k else None)
        proofs.append(dict(boundary=n, triangles=t))
    loop = w.LOOPS[1]
    peak = []
    for i in (516, 517, 518):
        places = tuple(w.add(w.scale(a[h], 1000 - i), w.scale(b[h], i)) for h in loop)
        peak.append([list(z) for z in w.fans(places)])
    late = w.fans(tuple((b if h == 5 else a)[h] for h in loop))
    return dict(
        asynchronous=asynchronous,
        only_five=[list(z) for z in late],
        peak=peak,
        prisms=proofs,
    )


def contrasts(start, logs):
    # Interventions on the preparation, scored on the books at home 0.
    base = logs[0][-1]
    rows = Counter()
    for i, k in product(range(20), range(3)):
        _, history, _, _ = law.run(0, flip(start, i, k))
        end = history[0][-1]
        for j in range(20):
            for r, (x, y) in enumerate(zip(base[j][0], end[j][0], strict=True)):
                if (i, k) == (j, r):
                    assert y == (-x.x, x.q, -x.y, x.w)
                else:
                    assert x == y
        for t in (2, 3):
            try:
                pair = tuple(
                    w.degree(tuple(command(history[h][t]) for h in loop))
                    for loop in w.LOOPS
                )
            except w.ContourZero:
                rows[f"v{4+t}_undefined"] += 1
                continue
            rows[f"v{4+t}_changed"] += int(pair != (1, -1))
    return dict(rows)


def run():
    if not __debug__:
        raise RuntimeError("Enable consistency checks")
    cases = []
    result = dict(cases=cases)
    for level, seed, reverse in (
        (0, 1044, False),
        (0, 1044, True),
        (1, 20261224, False),
        (1, 14253500, False),
    ):
        start = law.opening(20 * 4**level, seed)
        if reverse:
            start = flip(start, 2, 2)
        digest, logs = experiment(level, start)
        row = dict(seed=seed, reverse=reverse, digest=digest, **coverage(logs))
        cases.append(row)
        if not level:
            row["forecast"], (a, b, _) = compare(logs)
            if not reverse:
                result["interval"] = transport(a, b)
                result["controls"] = contrasts(start, logs)
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
