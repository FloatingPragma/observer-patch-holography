"""Verify every raw contact, classify additive meters and read the held triples."""

from collections import Counter, defaultdict, deque
from itertools import combinations, permutations, product
from math import gcd
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "check.py"))
MODEL = BASE["MODEL"]
OUTLETS = range(32, 38)


def witnesses(books, raw, local_marks):
    outlets = books[32:]
    counts = tuple(w.count(1) for w in outlets)
    grants = tuple(sum(1 if x < 3 else -1 for x in w) for w in outlets)
    marks = tuple(tuple(t for v, t in local_marks if v == u) for u in OUTLETS)
    projections = {
        "collection": counts,
        "collection and six local balances": (counts, grants),
        "ordered issues and receipt slots": tuple(
            bytes(min(x, 3) for x in w) for w in outlets
        ),
        "payer-resolved directions": tuple(outlets),
        "compact words with payload": tuple(raw[32:]),
        "compact words and local grants": (tuple(raw[32:]), marks),
    }
    return counts, grants, projections


def relation(a, b):
    diff = Counter(a)
    diff.subtract(b)
    return tuple(diff[u] for u in range(38))


def rank(groups):
    basis = {}
    for words in groups.values():
        for w in words[1:]:
            vector = list(relation(w, words[0]))
            for j, row in sorted(basis.items()):
                if vector[j]:
                    pivot, factor = row[j], vector[j]
                    vector = [
                        pivot * a - factor * b for a, b in zip(vector, row, strict=True)
                    ]
                    divisor = gcd(*vector)
                    if divisor > 1:
                        vector = [a // divisor for a in vector]
            if any(vector):
                j = next(i for i, a in enumerate(vector) if a)
                basis[j] = vector
    return len(basis)


def equality_chain(groups):
    neighbours = defaultdict(dict)
    for words in groups.values():
        for a, b in combinations(words, 2):
            v = relation(a, b)
            changed = [i for i, k in enumerate(v) if k]
            if len(changed) == 2:
                u, w = changed
                if v[u] == -v[w] and w not in neighbours[u]:
                    neighbours[u][w] = [list(a), list(b)]
                    neighbours[w][u] = [list(a), list(b)]
    tree = {}
    paths = {0: []}
    query = deque([0])
    while query:
        u = query.popleft()
        for v, record in sorted(neighbours[u].items()):
            if v not in paths:
                paths[v] = [*paths[u], [u, v, record]]
                tree[v] = [u, v, record]
                query.append(v)
    assert set(paths) == set(range(32))
    return list(tree.values()), paths[1]


def analyze():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    start, near, priority = MODEL["survey"]()
    cal = MODEL["MODEL"]["read"]("calibration.json.gz")
    cold = next(
        r for r in cal["openings"] if (r["seed"], r["reverse"]) == (5007, False)
    )
    base = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        "common"
    ]
    opening = list(start)
    initial = BASE["PREVIOUS"]["check_window"](
        base["prep"], base["grants"], near, priority, opening
    )
    offsets = [
        len(bytes.fromhex(t)) + len(s)
        for t, s in zip(cold["books"], initial, strict=True)
    ]
    programs = [(), *((u,) for u in range(38)), *product(range(38), repeat=2)]
    triples = [
        w
        for u, ns in [(0, (3, 11, 5)), (21, (6, 32, 22))]
        for w in [(u, u, u), *permutations(ns)]
    ]
    assert [row[0] for row in data] == list(map(list, programs + triples))
    groups = defaultdict(lambda: defaultdict(list))
    held = {}
    payloads = set()
    for word, raw, admissions, closing in data:
        actual = [bytes.fromhex(tape) for tape in raw]
        payloads.update(k >> 3 for tape in actual[32:] for k in tape)
        grants = Counter(word)
        ready = opening.copy()
        books = BASE["PREVIOUS"]["check_window"](raw, word, near, priority, ready)
        assert closing == [offsets[u] + len(books[u]) for u in OUTLETS]
        measured_marks = []
        hand = opening.copy()
        entries = [0] * 38
        for u in word:
            if u in OUTLETS:
                measured_marks.append([u, entries[u]])
            tape = BASE["PREVIOUS"]["expected"](near, priority, hand, [u])
            entries = [t + len(w) for t, w in zip(entries, tape, strict=True)]
        assert measured_marks == admissions
        count, external, dictionaries = witnesses(books, actual, admissions)
        assert sum(count) == len(word)
        assert external == tuple(grants[u] for u in OUTLETS)
        if len(word) < 3:
            for name, value in dictionaries.items():
                groups[name][value].append(tuple(word))
        else:
            held[tuple(word)] = (tuple(ready), count, external, dictionaries)
    assert payloads == {31}
    main = "compact words and local grants"
    tree, path = equality_chain(groups[main])
    tables = {
        name: {"observations": len(g), "rank": rank(g)} for name, g in groups.items()
    }
    assert tables["collection"]["rank"] == 37
    assert all(t["rank"] == 31 for k, t in tables.items() if k != "collection")
    assert len(tree) == 31
    results = {}
    for u, ns in [(0, (3, 11, 5)), (21, (6, 32, 22))]:
        h, c, x, d = held[(u, u, u)]
        for p in permutations(ns):
            h2, c2, x2, d2 = held[p]
            assert (h, c) == (h2, c2)
            assert (d[main] == d2[main]) == (u == 0)
            assert x == (0,) * 6 and x2 == ((0,) * 6 if u == 0 else (1, 0, 0, 0, 0, 0))
        results[str(u)] = {
            "outlets": list(c),
            "localDepositsAfterReplacement": list(x2),
        }
    return {
        "programs": len(programs),
        "held": len(triples),
        "readings": tables,
        "source0to1": path,
        "equalities": tree,
        "heldTriples": results,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    result = analyze()
    dest = HERE / "readings.json"
    assert json.loads(dest.read_text()) == result
    print(result["readings"], result["heldTriples"])
