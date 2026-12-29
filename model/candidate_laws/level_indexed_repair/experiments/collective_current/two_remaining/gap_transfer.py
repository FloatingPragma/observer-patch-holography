"""Audit one and two gaps on identical prefixes of complete-sphere records."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
region = run_path(str(HERE / "gap_region.py"))
tracks = run_path(str(HERE / "gap_tracks.py"))
reader = tracks["reader"]


def archive(name, digest):
    raw = gzip.decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    result = json.loads(raw)
    assert sorted(result) == list(map(str, range(83201, 83209)))
    return result


def decode(words):
    sites = {}
    for h, raw in words.items():
        u = int(h)
        near = region["contacts"](u)
        priority = sorted(near, key=lambda x: (x < 0, x))
        sites[u] = reader["Book"]((near, priority, raw))
    return sites


def pair(books, x, i):
    path = [[(x, i), (x, i)]]
    while True:
        targets = []
        for (u, j), multiplicity in Counter(path[-1]).items():
            event = books[u].intakes[j]
            if event.reserve:
                return path, "reserve"
            assert len(event.tickets) + multiplicity == 3
            for v in reader["skipped"](books[u], j):
                if v not in books:
                    return path, "edge"
                forecast = reader["predict"](books, u, j, v)
                k = reader["verify"](books[v], u, forecast)
                if k is None:
                    return path, "unlocated"
                targets.append((v, k))
        assert len(targets) == 2
        if targets[0][0] == targets[1][0]:
            assert targets[0] == targets[1]
            v, k = targets[0]
            assert len(books[v].intakes[k].tickets) == 1
        elif any(len(books[v].intakes[k].tickets) != 2 for v, k in targets):
            return path, "third"
        path.append(targets)


def routes(books, counts):
    for x in region["panel"](3):
        if -1 in books[x].near:
            continue
        for i, t in enumerate(books[x].intakes):
            if t.reserve or len(t.tickets) == 3:
                continue
            if len(t.tickets) == 1:
                path, stop = pair(books, x, i)
                counts["pairs"] += 1
                counts["pairs", stop] += 1
                counts["split"] += len(path) > 1
                counts["reunion"] += any(a == b for a, b in path[1:])
            else:
                counts["starts"] += 1
                path = tracks["trace"](books, x, i, counts)
                if len(path) > 1:
                    counts["moves"] += 1
                    yield path


def audit():
    region["certificate"]()
    old = archive("windows.json.gz", "2662c4b38d9684afa8c4f00853c80a38d99d425f6b0fd0f3bbd6255dbee67b1a")
    ends = archive("promises.json.gz", "b979ab473d37ebb9fcd9ef652fbf404c799e19ae1902207686bc70ce15c7381a")
    totals, examples = {}, {}
    for level, _, keep, _ in region["WINDOWS"]:
        counts = totals[level] = Counter()
        for seed, record in old.items():
            raw = record["words"][str(level)]
            books = decode(raw)
            assert sorted(books) == region["panel"](keep)
            paths = list(routes(books, counts))
            tail = ends[seed][str(level)]
            extended = decode({u: raw[u] + w for u, w in tail.items()})
            assert sorted(extended) == region["panel"](keep - 2)
            for path in paths:
                seen = tracks["credits"](books, path)
                assert seen == tracks["credits"](extended, path)
                # The two-contact premise must hold in the original sample.
                assert tracks["returned"](books, *path[0])
                payments = tracks["inspect"](extended, path, counts)
                counts["later"] += len(tracks["following"](books, path)) < len(payments)
                if level not in examples or len(seen) > len(examples[level][1]):
                    examples[level] = seed, seen, payments
    return totals, examples


def whole_pairs():
    totals = {}
    for level, seed, books in reader["openings"]():
        for h in reader["sample"]["centres"](level):
            counts = totals.setdefault((level, h), Counter())
            for i, t in enumerate(books[h].intakes):
                if len(t.tickets) != 1 or t.reserve:
                    continue
                path, stop = pair(books, h, i)
                counts["starts"] += 1
                counts[stop] += 1
                counts["split"] += len(path) > 1
                counts["reunion"] += any(a == b for a, b in path[1:])
                counts["furthest"] = max(counts["furthest"], len(path) - 1)
        del books
    return totals


def echo(books):
    """Match two consecutive returns. Price their contact intervals two ways."""
    a, b = 32669, 32670

    def offset(u, i):
        event = books[u].intakes[i]
        payers = tuple(v for v, _ in event.tickets)
        return 2 if u == a and payers != (32658, 32670) else 0

    i = next(i for i, t in enumerate(books[a].intakes) if t.credit == 41)
    rows = []
    for _ in range(2):
        n = dict(books[a].dispatch[i])[b]
        j = books[b].received[a][n - 1]
        m = dict(books[b].dispatch[j])[a]
        k = books[a].received[b][m - 1]
        assert k == i + 1
        assert books[a].intakes[k].tickets[-1] == (b, m)
        start, end = [books[a].intakes[r].credit for r in (i, k)]
        rows.append((start, n, books[b].intakes[j].credit, m, end,
                     10 + offset(a, k) - offset(a, i)))
        i = k
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, examples = audit()
    for level in results:
        print(level, dict(results[level]), examples[level])
    import sys
    if "--pairs" in sys.argv:
        for case, counts in whole_pairs().items():
            print(case, dict(counts))
