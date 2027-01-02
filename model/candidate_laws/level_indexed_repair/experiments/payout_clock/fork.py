"""Compare single paths against independent two-payment books at first return."""
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "local.py"))
A, B = 5357, 5521


def read(name, digest):
    data = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def opening():
    _, sink, excluded, header, rows = read("local", LOCAL["DIGEST"])[0]
    links = {u: (p, q, r) for u, p, q, r, _ in header}
    hand = {u: i for u, _, _, _, i in header}
    return links, hand, sink, excluded, rows


def unpack(rows):
    assert [v for v, _ in rows] == sorted({v for v, _ in rows})
    return {v: bytes.fromhex(w) for v, w in rows}


def parts(path, u):
    i, j, k = LOCAL["positions"](path, u)[:3]
    assert path[0] != u
    return path[:i+1], path[i:j+1], path[j:k+1]


def post(links, books, v, w):
    books[v].append(links[v].index(w))
    books[w].append(3 + sorted(links[w]).index(v))


def postings(links, path):
    books = defaultdict(bytearray)
    for v, w in zip(path, path[1:]):
        post(links, books, v, w)
    return books


def compare(links, prefix, p, q, actual, reverse=False):
    u = prefix[-1]
    assert p[0] == p[-1] == q[0] == q[-1] == u
    assert u not in p[1:-1] + q[1:-1]
    assert set(p[1:-1]).isdisjoint(q[1:-1])
    # The other chain may continue after this cut. Make no prediction about it.
    stop = min(len(p), len(q))
    expected = postings(links, prefix)
    for i in range(1, stop):
        pair = [p, q]
        if p[i] == q[i]:
            assert p[i] == u and i == stop - 1
            pair.sort(key=lambda leg: leg[i-1], reverse=reverse)
        for leg in pair:
            post(links, expected, leg[i-1], leg[i])
    assert actual == expected
    index = -2 if len(p) == len(q) else -1
    return sorted(links[u])[actual[u][index] - 3]


def distances(links, u, sink):
    depth = {u // 2: 0}
    queue = list(depth)
    for v in queue:
        for w in links[2*v]:
            if w != sink and w // 2 not in depth:
                depth[w // 2] = depth[v] + 1
                queue.append(w // 2)
    return {v: depth[v // 2] for v in links}


def counts(path, depth):
    return [sum(depth[v] <= r for v in path[1:]) for r in range(14)]


def check():
    links, hand, sink, excluded, panel = opening()
    depth = {u: distances(links, u, sink) for u in (A, B)}
    rows = read("fork", "e31b2a51ac0ce667ca68849ca0e7c41b01512a0ef533bf6552a5b462d2ea3c7b")
    assert [(s, u) for s, u, _ in rows] == [(s, u) for s, _ in panel for u in (A, B)]
    paths = {s: LOCAL["chain"](unpack(book), s, links, hand, sink) for s, book in panel}
    results = Counter()
    witnesses = {}
    grouped = {11: {}, 12: {}}
    assert sum(d <= 11 for d in depth[B].values()) == 396
    assert depth[B][5298] == 15 and depth[B][5307] == 12
    local = LOCAL["region"](links, A, B, 2)
    originals = {s: unpack(book) for s, book in panel}
    for s, u, entries in rows:
        prefix, p, q = parts(paths[s], u)
        assert not set(paths[s]).intersection(excluded)
        assert len(p) != len(q)
        payer = compare(links, prefix, p, q, unpack(entries))
        first = payer == p[-2]
        assert payer == (p if len(p) < len(q) else q)[-2]
        results[u, payer] += 1
        left, right = counts(p, depth[u]), counts(q, depth[u])
        r = 2 if u == A else 13
        assert left[r] != right[r] and first == (left[r] < right[r])
        assert left[13] != right[13] and first == (left[13] < right[13])
        if (s, u) == (5290, A):
            assert left[:2] == right[:2]
        if u == B and s in (5181, 5541):
            assert first == (s == 5541)
            assert all(originals[s].get(v) == originals[5181].get(v) for v in local)
        if u == B:
            cut = postings(links, prefix + p[1:] + q[1:])
            for r, group in grouped.items():
                key = tuple(sorted((v, bytes(w)) for v, w in cut.items() if depth[B][v] <= r))
                group.setdefault(key, Counter())[first] += 1
            assert (left[12] <= right[12]) == first
        if u == B and s in (5298, 5307):
            assert first == (s == 5298)
            assert (left[13], right[13]) == (82, 84 if first else 80)
            assert (len(p), len(q)) == (left[13]+1, right[13]+1)
            assert all(x >= y for x, y in zip(left[:13], right[:13]))
            if first:
                assert left[12] == right[12]
            witnesses[s] = [postings(links, route) for route in (prefix, p, q)]
    for idx, (x, y) in enumerate(zip(witnesses[5298], witnesses[5307], strict=True)):
        changes = {v for v in set(x) | set(y) if x.get(v) != y.get(v)}
        assert all(depth[B][v] >= 12 for v in changes)
        if idx == 1:
            assert not changes
        if idx == 2:
            assert changes == {5307, 5300, 5310} and depth[B][5307] == 12
    assert [sum(c[True] * c[False] for c in group.values())
            for group in grouped.values()] == [4, 0]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Receiver and next payer", check())
