"""Read the resting purchases, the current panel and the independent rim books."""

from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRICE = run_path(str(HERE.parent / "check.py"))
layout = cache(PRICE["P"]["layout"])
PHASE = {(1, 1): 1, (-1, -1): 1, (1, 0): 1, (0, 1): 1j, (-1, 0): -1, (0, -1): -1j}
ARMS = [(0, 0), (1, 0), (0, 1), (1, 1)]
CASES = [1, 12, 54, 71, 84, 3]
SELECTED = (54, 71, 84)
FIRST = (
    (65163, 65165),
    (65252, 64786),
    "receipts.json.gz",
    "5e3904c429c1e8bcc472ef9484cee0928c2559af4def22265bcbbd0f126c4c8d",
)
SECOND = (
    (64784, 65248),
    (64791, 65201),
    "second.json.gz",
    "e558a59e0975db2796c6967faeb39553ed676330d3a6a8834ff92adb7c301fec",
)


def decode(keys, words):
    if isinstance(words, dict):
        assert set(map(int, words)) <= set(keys)
        words = [words.get(str(w), "") for w in keys]
    return {u: bytes.fromhex(s) for u, s in zip(keys, words, strict=True)}


def combine(a, b):
    return {w: a[w] + b[w] for w in a}


def tickets(chart, books, closed=False):
    """Check all internal endpoints and the cyclic order of issues in each book."""
    for u, page in books.items():
        assert sum(page.count(k) for k in range(6)) == len(page)
        paid = page.translate(None, b"\x03\x04\x05")
        if paid:
            assert (
                paid
                == (bytes((0, 1, 2)) * (2 + len(paid) // 3))[
                    paid[0] : paid[0] + len(paid)
                ]
            )
        for i, v in enumerate(chart[u][0]):
            if v in books:
                assert page.count(i) == books[v].count(3 + chart[v][1].index(u))
            elif closed:
                assert not page.count(i) and not page.count(3 + chart[u][1].index(v))


def purchase(setup, flags, start, sales, chart):
    traps, donors = setup[:2]
    # A prepared grant at a vacant worker leaves no peer ticket. Verify
    # every received capture against a complete turn in its donor's book.
    assert not set(chart[donors[0]][0]) & set(chart[donors[1]][0])
    assert traps[1] not in chart[traps[0]][0]
    tickets(chart, start, True)
    for w, d, filled in zip(traps, donors, flags, strict=True):
        assert w in chart[d][0]
        assert sorted(start[d]) == [0, 1, 2] * filled
        assert len(start[w]) == filled
    assert sum(map(len, start.values())) == 6 * sum(flags)
    assert [tuple(bid) for bid, _ in sales] == list(product((1, 2), repeat=2))
    hits = []
    for bid, pages in sales:
        books = decode(start, pages)
        tickets(chart, books, True)
        jobs = [len(books[w]) for w in traps]
        assert jobs == [k + t - 1 for k, t in zip(bid, flags, strict=True)]
        assert all(all(x < 3 for x in books[w]) for w in traps)
        assert sum(map(len, books.values())) == 2 * sum(jobs)
        if jobs == [1, 1]:
            hits.append((sum(bid), books))
    # No incoming funds at either trap during the service. With one resident
    # left, paying one costs at least two minus the starting occupancy.
    [(cost, pages)] = hits
    assert cost == 4 - sum(flags)
    return cost, pages


def flow(chart, region, outside, pages):
    # Deliberately read the external books alone, without a source label.
    assert set(pages) == outside
    return sum(
        page.count(3 + chart[u][1].index(v)) - page.count(i)
        for u, page in pages.items()
        for i, v in enumerate(chart[u][0])
        if v in region
    )


def cuts(chart):
    outer = {w for w, (peers, _) in chart.items() if not set(peers) <= chart.keys()}
    assert len(outer) == 30 and len(chart) == 166
    assert outer.isdisjoint(PRICE["LOOPS"]["layout"](202, 0)[1].values())
    return chart.keys() - outer, outer


def signature(pages):
    return tuple(tuple(pages[u].count(i) for i in range(3)) for u in sorted(pages))


def pattern(g, sign=-1):
    if g == 0:
        return ((1, 1), (-1, -1)) * 8
    if g == 2:
        return ((-1, 0), (1, 0)) * 8
    assert g == 1
    return tuple((int(z.real), int(z.imag)) for z in (sign * 1j**k for k in range(16)))


def measure(books, flip):
    det = PRICE["LOOPS"]
    chart, at = det["layout"](202, flip)
    companion, values = det["measure"](chart, {v: books[u] for v, u in at.items()}, 12)
    return "".join(map(str, companion)), tuple((v[1], v[5]) for v in values)


def check(panel, case, arms, keys, flip):
    chart, _ = layout(202, flip)
    assert sorted(chart) == keys
    inside, outside = cuts(chart)

    def read(q):
        return flow(chart, inside, outside, {w: q[w] for w in outside})

    assert [tuple(a[0]) for a in arms] == ARMS
    target = signature(decode(keys, arms[-1][3]))
    sold = None
    counts = Counter()
    observations = []
    for flags, prior, bids, free, extra, loss, end, *trials in arms:
        start = decode(keys, prior)
        price, job = purchase(panel, flags, start, bids, chart)
        if sold is None:
            sold = job
        assert sold == job
        g = 4 - price
        q = decode(keys, free)
        finish = combine(q, decode(keys, extra))
        tickets(chart, q)
        tickets(chart, finish)
        assert signature(finish) == target and (signature(q) == target) == (g == 2)
        assert (loss, end) == (696 + g, 698)
        assert (read(q), read(finish)) == (88 + g, 90)
        if panel == SECOND:
            [probes] = trials
            assert len(probes) == 2
            for k, (same, exits, words) in enumerate(probes):
                test = combine(q, decode(keys, words))
                tickets(chart, test)
                assert read(test) == 89 + g and exits == loss + 1
                assert same == (signature(test) == target) == (g == 1 and not flags[k])
                counts["right" if same else "wrong" if g == 1 else "other"] += 1
        else:
            assert not trials
        companion, pairs = measure(q, flip)
        observations.append((companion, pairs))
        if panel == SECOND and case in SELECTED:
            raw = pattern(g)
            assert pairs[:12] == raw[:12]
            assert companion[:12] == ("1010", "0011", "0101")[g] * 3
            z = 1 if not g else -1
            for k, pair in enumerate(pairs[:12]):
                assert PHASE[pair] == z * 1j ** (g * k)
            miss = next((k for k in range(16) if pairs[k] != raw[k]), 16)
            assert (
                miss == {(0, 0): 12, (1, 0): 14, (0, 1): 16, (1, 1): 16}[tuple(flags)]
            )
            counts["values"] += 12
    (_, zero), (_, one), (bit, two), (both, last) = observations
    assert zero[:12] == pattern(0)[:12]
    if case != 3:
        assert one[:12] == pattern(1, 1 if case in (1, 12) else -1)[:12]
    if panel == FIRST:
        assert two[:12] not in [pattern(1, s)[:12] for s in (1, -1)]
        assert both[:12] == "0101" * 3 and last[:12] != pattern(2)[:12]
        if case == 54:
            assert two == pattern(2)
        if case in (3, 84):
            assert two == pattern(0)
    elif case in (1, 12):
        assert two[0] == (1, -1) and two[1:] == pattern(1, 1)[1:]
        assert last == pattern(2)
    elif case == 3:
        assert one[:12] == pattern(0)[:12] and bit[:12] == "1010" * 3
        assert two[:12] != pattern(1)[:12] and last[1] == (0, 0)
        assert last[2:] == pattern(2)[2:]
    return counts


def run():
    for panel in FIRST, SECOND:
        raw = decompress((HERE / panel[2]).read_bytes())
        assert sha256(raw).hexdigest() == panel[3]
        rows = json.loads(raw)
        assert [(r, f, i) for r, f, i, *_ in rows] == list(
            product((False, True), (False, True), CASES)
        )
        total = Counter()
        for rev, flip, i, keys, arms in rows:
            total.update(check(panel, i, arms, keys, flip))
        assert total == (
            {}
            if panel == FIRST
            else {"values": 576, "right": 48, "wrong": 48, "other": 96}
        )
        print(panel[0], len(rows) * 4, "purchases and restored free runs", dict(total))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
