"""A causal prediction at 25, using no child reports of the six workers."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(
    str(
        HERE.parents[2]
        / "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/forks.py"
    )
)
step, phase, sites = F["trip"], F["phase"], F["TREE"]


def price(path, exit_to, previous_long):
    if previous_long:
        assert exit_to == 640 and len(path) == 1
        return 3
    return max(3, (len(path) + 1) // 2) if exit_to == 2 else 6


def decoder():
    words, table, short = {}, {}, defaultdict(set)
    for orbit in F["cycles"](7, 3, 120):
        h = min(orbit)
        rows = []
        for _ in range(120):
            new, path, end = step(h, 7)
            assert new in orbit and phase(h) == phase(new)
            rows.append((h, path, end))
            h = new
        d = phase(h)
        word = [
            price(p, t, len(rows[i - 1][1]) == 11) for i, (_, p, t) in enumerate(rows)
        ]
        words[d] = word
        c = sum(word[i] == word[(i + 10) % 120] == 4 for i in range(120))
        assert (word.count(5), c) == [(2, 0), (1, 0), (1, 1)][d]
        for i, (h, p, t) in enumerate(rows):
            key = tuple((word * 2)[i + 75 : i + 120])
            table[key] = h
            short[key[1:]].add((h, word[i]))
    assert len(table) == 360 and len(short) == 359
    assert [v for v in short.values() if len(v) > 1] == [
        {((1, 2, 1, 0, 1, 1), 4), ((1, 2, 2, 2, 1, 1), 5)}
    ]
    assert Counter(tuple((words[1] * 2)[i : i + 10]) for i in range(120)) == Counter(
        tuple((words[2] * 2)[i : i + 10]) for i in range(120)
    )
    # Seven binary partitions up to complement. One parity bit per count is best.
    keys = [
        (tuple((w * 2)[i + 69 : i + 120]), table[tuple((w * 2)[i + 75 : i + 120])])
        for w in words.values()
        for i in range(120)
    ]

    def encode(b, n):
        return {tuple(k in b for k in past[-n:]): h for past, h in keys}

    for b in ((3,), (4,), (5,), (6,), (3, 4), (3, 5), (3, 6)):
        assert len(encode(b, 50)) < 360
        assert (len(encode(b, 51)) == 360) == (b == (3, 5))
    return table, encode((3, 5), 51)


def compare(decoders, row, seed, reverse):
    table, parity = decoders
    peers, books = F["replay"](row, seed, reverse)
    # Only this book goes into the prediction. Delay the target by one extra trip.
    x = books[25]
    receipts = [i for i, k in enumerate(x) if k == 11 + peers[25].index(2)]
    counts = []
    for a, b in zip(receipts, receipts[1:]):
        s = x.index(10, a + 1, b)
        counts.append(sum(k < 11 for k in x[s + 1 : b]))
    prediction = {}
    for j in range(66, len(counts) + 2):
        h = table[tuple(counts[j - 46 : j - 1])]
        assert parity[tuple(k % 2 for k in counts[j - 52 : j - 1])] == h
        prediction[j] = step(h, 7)[0]

    # Establish the causal order by matching the last receipt from 25 before launch.
    pays = [i for i, k in enumerate(x) if k == 10]
    received, links = 0, []
    for k in books[2]:
        if k == 11 + peers[2].index(25):
            received += 1
        if k == 9:
            assert received
            links.append(pays[received - 1])
    assert received == len(pays)
    assert len(links) in (len(counts), len(counts) + 1)
    assert all(receipts[i - 1] < links[i] for i in range(1, len(links)))
    late = sum(receipts[i] >= links[i] for i in range(len(links)))

    # Read independent reports and compare routes, including the final launch.
    at, last, long = Counter(), dict.fromkeys(sites), False
    for i in range(len(links)):
        if i in prediction:
            assert prediction[i] == tuple(last.values())
            assert phase(prediction[i]) == {1477: 1, 1901: 2, 2026: 2, 2: 0}[seed]
        path = []
        prev, u = 2, 7
        while u in last:
            r, k = books[u][at[u] : at[u] + 2]
            assert r == 11 + peers[u].index(prev) and 8 <= k <= 10
            at[u] += 2
            last[u] = k - 8
            path.append((u, k - 8))
            prev, u = u, F["DOORS"][u][k - 8]
        if i < len(counts):
            assert counts[i] == price(path, u, long)
        long = len(path) == 11
        if i in prediction:
            assert step(prediction[i], 7) == (tuple(last.values()), tuple(path), u)
    assert all(at[u] == len(books[u]) for u in sites)
    return len(links) - 66, late


def check():
    table = decoder()
    raw = gzip.decompress(F["ARCHIVE"].read_bytes())
    assert sha256(raw).hexdigest() == F["DIGEST"]
    totals = [
        compare(table, row, seed, rev)
        for row, (seed, rev) in zip(
            json.loads(raw), product(F["SEEDS"], (False, True)), strict=True
        )
    ]
    print("Forecasts and missing direct precedences", totals)
    assert tuple(map(sum, zip(*totals, strict=True))) == (4308, 10)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
