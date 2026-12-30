"""Independent audit of a paid source, its mandatory door changes, and free probes."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def receipt(page, home, offset):
    assert page.get(home), (home, offset)
    byte = page[home].popleft()
    assert 3 * offset <= byte % 8 < 3 * (offset + 1)
    return byte


def flight(words, start, chart, sink):
    page = {int(h): deque(bytes.fromhex(tape)) for h, tape in words.items()}
    h = start
    path = []
    while h != sink and page.get(h):
        send = receipt(page, h, 0)
        door = send % 8
        v = chart[h][0][door]
        if v != sink:
            landing = receipt(page, v, 1)
            assert chart[v][1][landing % 8 - 3] == h and send // 8 == landing // 8
        path.append((h, door, v))
        h = v
    assert not any(page.values())
    return path, h


def survey(two, chart, sink):
    ready = {}
    for lane, words in enumerate(two):
        sent, received = Counter(), Counter()
        for text, tape in words.items():
            h = int(text)
            entries = bytes.fromhex(tape)
            if h % 2 == lane:
                assert len(entries) == 3
                first = entries[0] % 8
                assert [b % 8 for b in entries] == [(first + j) % 3 for j in range(3)]
                ready[h] = first
                for byte in entries:
                    v = chart[h][0][byte % 8]
                    if v != sink:
                        sent[h, v, byte // 8] += 1
            else:
                for byte in entries:
                    assert 3 <= byte % 8 < 6
                    u = chart[h][1][byte % 8 - 3]
                    received[u, h, byte // 8] += 1
        assert sent == received
    assert set(ready) == set(chart)
    return ready


def distances(chart, starts, forbidden=()):
    banned = set(forbidden)
    out = {h: 0 for h in starts if h not in banned}
    pending = deque(out)
    while pending:
        u = pending.popleft()
        if u not in chart:
            continue
        for v in chart[u][0]:
            if v not in out and v not in banned:
                out[v] = out[u] + 1
                pending.append(v)
    return out


def disjoint_paths(chart, starts, target, sink):
    """Greedy vertex-disjoint witness routes. No maximality is needed."""
    paths = []
    used = {target}
    while True:
        previous = {h: None for h in sorted(starts - used)}
        queue = deque(previous)
        while queue and sink not in previous:
            u = queue.popleft()
            for v in chart[u][0]:
                if v not in previous and v not in used:
                    previous[v] = u
                    queue.append(v)
        if sink not in previous:
            return paths
        path = []
        h = previous[sink]
        while h is not None:
            path.append(h)
            h = previous[h]
        paths.append(list(reversed(path)))
        used.update(path)


def verify(row, late):
    source, target, sink = (row[k] for k in ("source", "target", "sink"))
    chart = {int(h): r for h, r in row["chart"].items()}
    baseline, wake = [survey(books, chart, sink) for books in row["survey"]]
    training, end = flight(row["training"], source, chart, sink)
    assert end == sink
    stops = [u for u, _, _ in training]
    dist = distances(chart, [source])
    bound = min(5, max(dist[u] for u in stops))
    assert target == (
        list(dict.fromkeys(stops))[-1]
        if late
        else next(u for u in stops if dist[u] == bound)
    )
    formation, end = flight(row["formation"], source, chart, sink)
    assert end == target and formation == training[: stops.index(target)]
    paid = Counter(u for u, _, _ in formation)
    received = Counter(v for _, _, v in formation)
    counts = Counter((u, k) for u, k, v in formation)
    assert received[sink] == paid[sink] == 0 and paid[source] > 0
    for u in chart:
        for k, v in enumerate(chart[u][0]):
            assert paid[u] // 3 <= counts[u, k]
            if v != target:
                assert counts[u, k] <= paid[v]
        assert received[u] - paid[u] == (u == target) - (u == source)
        assert wake[u] == (baseline[u] + paid[u]) % 3
    changed = {h for h, n in paid.items() if n % 3}
    assert changed == {h for h in chart if wake[h] != baseline[h]}
    restored = {h for h, count in paid.items() if count % 3 == 0}
    for h in {source} | restored:
        assert sink not in distances(chart, [h], changed | {target})
    witnesses = disjoint_paths(chart, restored | {source}, target, sink)
    assert witnesses and all(set(p) & changed for p in witnesses)
    # Control: putting the unit directly into D made no payment, and its
    # measured doors still permit at least one route from A avoiding D.
    assert changed and sink in distances(chart, [source], {target})
    for books, price in zip(row["bids"], (2, 1, 1), strict=True):
        assert books[:-1] == [[]] * price
        u, send, v, at = books[-1]
        assert u == target and chart[u][0][send % 8] == v
        assert 3 <= at % 8 < 6 and chart[v][1][at % 8 - 3] == u and send // 8 == at // 8

    depth = distances(chart, [target])
    depth.pop(sink)
    emit = {source, target, *row["standardSources"]}
    for n in set(depth.values()):
        shell = [h for h, d in depth.items() if d == n]
        emit.update((min(shell), max(shell)))
    assert emit == set(map(int, row["probes"]))
    altered = []
    radial = Counter()
    signs = {}
    readings = {}
    for key, pair in row["probes"].items():
        start = int(key)
        (direct, end0), (formed, end1) = [
            flight(words, start, chart, sink) for words in pair
        ]
        assert end0 == end1 == sink
        i = next((i for i, (h, _, _) in enumerate(direct) if h in changed), len(direct))
        assert direct[:i] == formed[:i]
        if i == len(direct):
            assert direct == formed
        else:
            u, k, v = direct[i]
            predicted = (k + paid[u]) % 3
            assert (
                formed[i] == (u, predicted, chart[u][0][predicted]) and k != predicted
            )
            new = formed[i][2]
            altered.append((depth[u], i, u, v, new, start))
            if v != sink and new != sink:
                delta = depth[new] - depth[v]
                radial[delta] += 1
                signs.setdefault(depth[u], set()).add(delta)
                prior_visits = Counter(z for _, _, z in direct[:i])
                # Local incoming-credit clock at the first different payment.
                readings[start] = dict(
                    closest=min(depth[h] for h, _, _ in direct[: i + 1]),
                    payerCredits=[
                        row["opening"][str(u)][1] + prior_visits[u],
                        row["opening"][str(u)][1] + received[u] + prior_visits[u],
                    ],
                    landingCredits=[
                        row["opening"][str(v)][1] + prior_visits[v] + 1,
                        row["opening"][str(new)][1]
                        + received[new]
                        + prior_visits[new]
                        + 1,
                    ],
                )

    assert altered
    if restored:
        to_boundary = distances(chart, changed | {target})
        interior = max((to_boundary[h], h) for h in restored)
    else:
        interior = (0, None)
    return dict(
        A=source,
        D=target,
        formation=len(formation),
        changed=len(changed),
        restored=len(restored),
        independentPaths=len(witnesses),
        interior=interior,
        held=len(emit),
        altered=len(altered),
        farthest=max(altered),
        longest=max(altered, key=lambda item: item[1]),
        farthestClocks=readings.get(max(altered)[-1]),
        radial=dict(sorted(radial.items())),
        opposite=sorted(k for k, ds in signs.items() if min(ds) < 0 < max(ds)),
        first_distinct_home=sum(v != f for _, _, _, v, f, _ in altered),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name in ("books.json.gz", "late.json.gz"):
        data = json.loads(gzip.decompress((HERE / name).read_bytes()))
        assert set(data) == {"1", "2"}
        for level, row in data.items():
            print(name, level, verify(row, name.startswith("late")))
