"""Read the pulse order from the signed books. No scheduling data or timestamps."""
from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire_local.py"))
DIGEST = "0281d0d1a4e3525c5f523d652af1c772c9a26e920cd59b6f39e48ae5b20af486"


def chain(books, source, links, initial, sink):
    """The one live payment consumes an issue and the matching receipt."""
    stream = {v: iter(words) for v, words in books.items()}
    path, visits, u = [], Counter(), source
    while u != sink:
        path.append(u)
        door = next(stream[u])
        assert door == (initial[u] + visits[u]) % 3
        visits[u] += 1
        v = links[u][door]
        if v != sink:
            assert next(stream[v]) == 3 + sorted(links[v]).index(u)
        u = v
    assert all(next(it, None) is None for it in stream.values())
    return path


def select(links, initial, sink, a, b):
    """Independent check of coverage only. No path lengths enter timing."""
    chosen = set()
    for source in links:
        seen = {a: [], b: []}
        hand = {}
        u = source
        while u != sink:
            i = hand.get(u, initial[u])
            hand[u] = (i + 1) % 3
            v = links[u][i]
            if v in seen and len(seen[v]) < 3:
                seen[v].append(u)
            u = v
        if (tuple(seen[a]), tuple(seen[b])) == ACQ["PREFIX"]:
            chosen.add(source)
    return chosen


def region(links, a, b, radius):
    homes = {a // 2, b // 2}
    for _ in range(radius):
        homes |= {v // 2 for u in homes for v in links[2 * u]}
    return {2 * u + k for u in homes for k in (0, 1)}


def positions(path, u):
    # The initial grant is not a receipt.
    return [i for i, v in enumerate(path) if i and v == u]


def comparison(path, a, b, middle):
    x, y = positions(path, a), positions(path, b)
    stops = [x[0], x[middle], x[middle + 1]], [y[0], y[2], y[3]]
    return tuple(i < j for i, j in zip(*stops, strict=True))


def sharp(joint):
    """The threshold is an infimum for the twelve receipts alone."""
    for delta in (Q(1, 2), Q(1, 10**6)):
        dates = {"A": [], "B": []}
        t = 0
        for i, u in enumerate(joint):
            if i:
                t += 1 if joint[i - 1] == u else delta
            dates[u].append(t)
        a, b = ([y - x for x, y in zip(row, row[1:])] for row in dates.values())
        if joint[0] == "B":
            a, b = b, a
        high = 2 + 2 * delta
        assert a == [1, high, 1, 1, high] and b == [1, 1, high, 1, 1]
        assert a[1] * b[2] > (b[0] + b[1]) * (a[2] + a[3])
        assert a[4] * b[2] > (b[3] + b[4]) * (a[2] + a[3])
        assert (high**2 - 1) / (high**2 + 1) > Q(3, 5)


def panel(books, paths, local, a, b, x):
    complete, early = Counter(), Counter()
    for source, path in paths.items():
        i, j, w = (positions(path, u) for u in (a, b, 5530))
        assert tuple(tuple(path[p - 1] for p in row[:3]) for row in (i, j)) == ACQ["PREFIX"]
        first = path[w[0] - 1]
        assert (len(i) >= 4) == (len(j) >= 4)
        later = "-"
        if len(i) >= 4:
            assert max(i[2], j[2], w[0]) < min(i[3], j[3])
            later = "A" if i[3] < j[3] else "B"
            assert (i[0] < j[0]) == (i[3] < j[3]) != (i[2] < j[2])
        early[first, later] += 1
        joint = "".join("A" if v == a else "B" for v in path[1:] if v in (a, b))
        repeat = "AABBBA" if i[0] < j[0] else "BBAAAB"
        assert all(v == repeat[t % 6] for t, v in enumerate(joint))
        if source in local or any(books[source].get(u) != books[x].get(u) for u in local):
            continue
        complete[first, joint] += 1
    assert complete == {(5535, "AABBBAAABBBA"): 4, (5515, "BBAAABBBAAAB"): 24}
    for _, joint in complete:
        sharp(joint)
    assert early == {
        (5535, "A"): 31, (5535, "-"): 13, (5515, "B"): 54,
        (5515, "A"): 20, (5515, "-"): 35, (5525, "B"): 2,
    }
    return complete, early


def check():
    data = decompress((HERE / "local.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    counts = []
    for row, case in zip(json.loads(data), ACQ["CASES"], strict=True):
        level, sink, excluded, header, records = row
        screen, x, y, a, b, radius, nx, ny = case
        assert level == screen
        links = {u: (p, q, r) for u, p, q, r, _ in header}
        hand = {u: i for u, _, _, _, i in header}
        books = {s: {v: bytes.fromhex(w) for v, w in batch} for s, batch in records}
        paths = {s: chain(book, s, links, hand, sink) for s, book in books.items()}
        assert all(not set(excluded).intersection(book) for book in books.values())
        assert (len(paths[x]), len(paths[y])) == (nx, ny)
        local = region(links, a, b, radius)
        assert not {x, y}.intersection(local)
        assert all(books[x].get(u) == books[y].get(u) for u in local)
        counts.append((len(local), sum(len(books[x].get(u, b"")) for u in local)))
        middle = 1 if level == 202 else 2
        assert comparison(paths[x], a, b, middle) == (True, False, True)
        assert comparison(paths[y], a, b, middle) == (False, True, False)
        if level == 4:
            assert len(links) == 10200 and set(books) == select(links, hand, sink, a, b)
            assert 5530 not in local and 5530 in region(links, b, b, 3)
            for s, payer in ((x, 5535), (y, 5515)):
                assert paths[s][positions(paths[s], 5530)[0] - 1] == payer
            panel(books, paths, local, a, b, x)
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Matching registers and postings", check())
