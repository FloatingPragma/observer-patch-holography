"""Two local counters, then an exact test of one counter per observer."""

from bisect import bisect_left, bisect_right
from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read():
    return json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))


def counter(book, peer):
    """Return phase-adjusted issues, direct receipts and the paired date doubled."""
    ops = [word % 8 for word in bytes.fromhex(book["words"])]
    first = next(op for op in ops if op < 3)
    direct = book["near"].index(peer)
    partner = 3 + book["priority"].index(peer)
    phase = 2 - (direct - first) % 3
    d = m = r = 0
    dates = []
    for op in ops:
        if op < 3:
            assert op == (first + d) % 3
            d += 1
            r = 0
        else:
            assert op < 6 and r < 3
            m += int(op == partner)
            dates.append((d + phase, m, d + phase + r + 3 * m))
            r += 1
    assert all(x[2] < y[2] for x, y in zip(dates, dates[1:]))
    return dates


def predict(sender, receiver):
    """No clock marks enter. Both compact records run through clearance."""
    s = [i for i, _, _ in sender]
    t = [z - 3 * m for _, m, z in sender]
    direct = [m for _, m, _ in sender]
    assert all(x < y for x, y in zip(t, t[1:]))
    for i, m, _ in receiver:
        lo = bisect_left(s, 3 * m)
        hi = min(bisect_right(t, 3 * m + 1), bisect_right(direct, i // 3))
        assert lo <= hi <= lo + 2
        yield lo, hi


def score(stars):
    tally = Counter()
    assert set(stars) == {
        f"{level}/{seed}"
        for level in (0, 1, 2, 3, 4, 202)
        for seed in (3001, 3002, 3003)
    }
    for star in stars.values():
        books = star["books"]
        assert set(map(int, star["arms"])) == set(books["0"]["near"])
        for v, arm in star["arms"].items():
            pair = counter(books["0"], int(v)), counter(books[v], 0)
            tally["pairs"] += 1
            for i in range(2):
                sender, receiver = pair[1 - i], pair[i]
                bounds = list(predict(sender, receiver))
                for (_, _, z), (lo, hi), a in zip(
                    receiver, bounds, arm["marks"][i], strict=True
                ):
                    assert lo <= a <= hi
                    if a:
                        assert sender[a - 1][2] <= z + 1
                    tally[f"width{hi - lo}"] += 1
                    tally["beyond direct"] += int(a > lo)
    return dict(tally)


def decode(book):
    """Feature vector at each receipt. Match contacts by neighbour and ordinal."""
    words = bytes.fromhex(book["words"])
    first = next(b % 8 for b in words if b % 8 < 3)
    count = [0] * 6
    intakes = credit = debit = r = 0
    sends = {}
    gets = {}
    features = {}
    for b in words:
        op = b % 8
        assert op < 6
        count[op] += 1
        if op < 3:
            assert op == (first + debit) % 3
            peer = book["near"][op]
            sends[peer, count[op]] = (credit, b >> 3)
            debit += 1
            r = 0
        else:
            assert r < 3
            if r == 0:
                intakes += 1
            credit += 1
            peer = book["priority"][op - 3]
            gets[peer, count[op]] = (credit, b >> 3)
            # Include the cyclic payments already funded by earlier receipts
            # of this intake, in addition to the actual payment counters.
            advanced = count[:3]
            for t in range(r):
                advanced[(first + debit + t) % 3] += 1
            features[credit] = count[:] + [intakes] + advanced
            r += 1
    return features, sends, gets


def certificate(books, steps):
    data = {int(i): decode(b) for i, b in books.items()}
    terms = {h: [0] * 10 for h in data}
    origins = Counter()
    for x, y, ordinal, n in steps:
        assert type(n) is int and n > 0
        i, outgoing = data[x][1][y, ordinal]
        j, incoming = data[y][2][x, ordinal]
        assert outgoing == incoming and i > 0
        for h, v, sign in ((x, i, 1), (y, j, -1)):
            origins[h] += n * sign
            for k, c in enumerate(data[h][0][v]):
                allowance = 3 if k == 6 else 1
                terms[h][k] += n * (sign * 6 * c - allowance)
    if any(origins.values()) or not terms or min(min(v) for v in terms.values()) <= 0:
        raise ValueError("The comparisons do not give a contradiction.")
    return terms


def verify(records, weights):
    assert set(weights) == set(records["chains"]) == {"1477", "3003"}
    for seed, chain in records["chains"].items():
        terms = certificate(chain["books"], weights[seed])
        print(seed, len(weights[seed]), "comparisons", terms)
    tally = score(records["stars"])
    assert tally == dict(
        pairs=54, width0=69280, width1=51163, width2=42305, **{"beyond direct": 2224}
    )
    print(tally)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay.")
    verify(read(), json.loads((HERE / "weights.json").read_bytes()))
