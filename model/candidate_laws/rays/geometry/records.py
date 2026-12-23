"""Recover the labeled triangulation and local write numbers from the paired readings."""

import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path

SEEDS = (23122631, 23122632)
PINS = {
    "ring20_23122631.json.gz": "e62dc9dd4b550044e1b5139829b0be36a2f9ac850591190432276d5db88e7195",
    "ring20_23122632.json.gz": "541a9653e3caecc42fb0cc23b12ec7bcea53d2a813ea56f9ddc000d77206a25d",
    "ring80_23122631.json.gz": "953411f5d3484e2f62822a922f691901b74fba1e8cf0bdf86be3dfd00005fa18",
    "ring80_23122632.json.gz": "c00adf478478e31ee1d7cf68d4c9d08a953ce21ad4d148d88ea3b51f97db89a1",
}


def read(n, seed):
    path = Path(__file__).resolve().parents[1] / "records" / f"ring{n}_{seed}.json.gz"
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == PINS[path.name]
    obj = json.loads(raw)
    assert obj["seed"] == seed
    books = {}
    entries = {}
    for h, log in obj["journal"].items():
        pages = []
        seen = set()
        for _, batch in log:
            page = set()
            for k, loc in batch:
                word, other = obj["slots"][loc]
                k = tuple(k)
                assert word == other == entries.setdefault(k, word) and k not in seen
                assert len(word) == 2 and all(len(col) == 13 for col in word)
                seen.add(k)
                page.add(k)
            assert page
            pages.append(page)
        assert len(seen) == 3 * n
        books[int(h)] = pages
    assert len(entries) == 3 * n and set(books) == set(range(n))
    return books, entries


def contacts(books):
    starts = defaultdict(set)
    for h, log in books.items():
        for k in log[0]:
            starts[k].add(h)
    assert all(len(pair) == 2 for pair in starts.values())
    return starts


def distances(graph, sources):
    seen = set(sources)
    while True:
        more = {v for u in seen for v in graph[u]} - seen
        if not more:
            return seen
        seen.update(more)


def infer(books):
    pairs = contacts(books)
    assert set(pairs) == set.union(*books[0])
    common = Counter(tuple(sorted(s)) for s in pairs.values())
    assert set(common.values()) == {2}
    faces = {h: {a for a, r in log[0]} for h, log in books.items()}
    assert all(len(f) == 3 for f in faces.values())
    assert len(set(map(frozenset, faces.values()))) == len(faces)
    graph = {h: set() for h in faces}
    edges = Counter()
    for u, v in common:
        graph[u].add(v)
        graph[v].add(u)
        side = faces[u] & faces[v]
        assert len(side) == 2 and {a for (a, r), s in pairs.items() if s == {u, v}} == side
    assert set(map(len, graph.values())) == {3} and distances(graph, {0}) == set(graph)
    for f in faces.values():
        edges.update(combinations(sorted(f), 2))
    assert set(edges.values()) == {2} and len(edges) == len(common)
    points = sorted(set.union(*faces.values()))
    assert len(points) - len(edges) + len(faces) == 2
    for p in points:
        star = {h for h, f in faces.items() if p in f}
        link = {h: graph[h] & star for h in star}
        assert set(map(len, link.values())) == {2} and distances(link, {min(star)}) == star
    return graph, faces, edges, points


def distance(graph, i):
    d = {i: 0}
    q = [i]
    for x in q:
        for y in graph[x]:
            if y not in d:
                d[y] = d[x] + 1
                q.append(y)
    return d


def prepare(releases):
    """Equal cumulative addresses after the third addition, then equal fresh batches."""
    a, b = (data[0] for data in releases)
    graph, faces, edges, points = infer(a)
    assert infer(b) == (graph, faces, edges, points)
    for i in graph:
        assert set.union(*a[i][:3]) == set.union(*b[i][:3])
        assert a[i][3:] == b[i][3:]
    return a, graph, faces, edges, points


def clock(coarse, fine, seed):
    """Test one candidate event match by counting strictly ordered triples."""
    old, words = coarse
    new, copies = fine
    assert all(copies[k] == w for k, w in words.items())

    def ticks(book):
        return {q: t for t, batch in enumerate(book, 1) for q in batch}

    totals = Counter()
    anchors = [(0, 1), (0, 3), (1, 2)] if seed == SEEDS[0] else [(0, 3), (0, 2), (1, 4)]
    for h, book in new.items():
        x, y = ticks(old[h // 4]), ticks(book)
        freq = Counter((x[q], y[q]) for q in words)
        misses = 0
        for a, b, c in combinations(sorted(freq), 3):
            if a[0] < b[0] < c[0] and a[1] < b[1] < c[1]:
                ok = (c[1] - a[1]) * (b[0] - a[0]) == (c[0] - a[0]) * (b[1] - a[1])
                count = freq[a] * freq[b] * freq[c]
                totals["fit" if ok else "miss"] += count
                if not ok:
                    misses += count
        assert misses > 0
        if h == 0:
            example = [(x[q], y[q]) for q in anchors]
            assert example == [(1, 1), (2, 2), (3, 5)]
            if seed == SEEDS[0]:
                assert (x[0, 4], y[0, 4]) == (3, 3)
    return dict(
        seed=seed,
        inherited=len(words),
        children=len(new),
        triples=dict(totals),
        home0_keys=anchors,
        write_pairs=example,
    )
