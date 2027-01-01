"""Test the first-gateway reading and a common phase comparison with no global clock."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import accumulate
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "relay.py"))
D, E = R["D"], R["E"]
ARMS = Path(E["__file__"]).parent
K = run_path(str(ARMS / "twins/check.py"))
S = run_path(str(HERE.parent / "spacing.py"))
B = run_path(str(HERE.parent / "arrival/read.py"))
RAW = "1eab73275af8b25b83ed49ceb573d41c0869d2bce9c61f796e9019c13c3fbfb4"


def turns(book):
    return [i for i, x in enumerate(book) if x == 2]


def rotations():
    raw = decompress((HERE / "stopped.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RAW
    rows = iter(json.loads(raw))
    visible = {}
    branches = Counter()
    n = 0
    for pr, h, pair, fill, m, _, cut, words, marks in K["load"]():
        if tuple(pair) != K["PAIR"] or tuple(h[1:7]) != K["FIRST"][1:7]:
            continue
        p, H, F, M, at, last, port, back, echo, x, y = next(rows)
        assert (p, H, F, M) == (pr, h, fill, m)
        assert (at, last, back) == (1, 0, 10) and port == echo
        a = (0, 1, 7).index(port)
        assert a == h[0]
        books = tuple(map(bytes.fromhex, words))
        signed = [bytes(int(t >= 3) for t in books[j]) for j in (0, 7)]
        key = (pr, tuple(fill), m)
        observation = (books[1:7], signed, cut, marks, x, y)
        assert visible.setdefault(key, observation) == observation
        branches[key, a, h[7]] += 1
        # Count every complete interval ending at a subsequent working issue.
        for u in (0, 7):
            t = turns(books[u])
            for j, code in enumerate(books[u]):
                if code < 3:
                    continue
                z = bisect_left(t, j)
                if 0 < z < len(t):
                    assert j - t[z - 1] - 1 == h[u] and t[z] - j == 3 - h[u]
                    n += 1
        yield "rotations", pr, books, 40
    assert next(rows, None) is None and len(visible) == 40
    assert len(branches) == 360 and set(branches.values()) == {1}
    print(
        "Signed controls, stopped direct reports and complete gaps",
        len(visible),
        len(branches),
        n,
    )


def panel():
    yield from rotations()
    for pr, pair, h, first, m, u, cut, words, marks in B["load"]():
        yield "echo", pr, tuple(map(bytes.fromhex, words)), first
    for pr, _, _, raw, _, _ in E["load"]():
        yield "original", pr, tuple(map(bytes.fromhex, raw)), 40
    for key, pr, b in S["external"](ARMS):
        yield key, pr, b, 40


def clocks(books, lead):
    # Use comparison units T=6000 and translate to positive labels.
    result = {}
    for u in (0, 7):
        h = next(x for x in books[u] if x < 3)
        base = 12000 - (lead if u else 0)
        observed = []
        issued = 0
        for op in books[u]:
            if op < 3:
                assert op == (issued + h) % 3
                issued += 1
                observed.append(base + 2000 * (issued + h))
            else:
                assert issued % 3 == 0
                observed.append(base + 2000 * (issued + h) + 1000)
        assert issued % 3 == 0
        result[u] = observed
    return result


def certificate():
    # Inspect the two opposing phase inequalities by directed ordinal.
    rows = E["load"]()
    for idx in (29, 143):
        pr, plan, _, raw, _, _ = rows[idx]
        books = tuple(map(bytes.fromhex, raw))
        paid = D["routes"](pr, books)
        assert books[0].index(2) == (2 if idx == 29 else 3)
        if idx == 29:
            assert not pr and plan == [8, 8, 21, 21, 21, 38, 10, 3]
            # Receipt at 19 after A1. Its payment by 8 precedes B2.
            assert paid[0][0] == (3, 1, 5)
            assert paid[6][1:3] == [(3, 1, 7), (4, 5, 3)]
            assert paid[4][1] == (2, 5, 4) and paid[4][3] == (4, 7, 4)
            assert turns(books[7])[1] == 4
        else:
            assert pr and plan == [8, 8, 8, 8, 8, 8, 38, 3]
            # B3 precedes the payment by 8 received after A2.
            assert paid[4][2:4] == [(4, 7, 7), (5, 3, 3)]
            assert paid[2][2:4] == [(4, 3, 4), (5, 1, 10)]
            assert paid[0][2] == (8, 1, 12)
            assert turns(books[7])[2] == 7


def shift_receipts(dates, book, delta):
    return [t + (delta if op >= 3 else 0) for op, t in zip(book, dates, strict=True)]


def phase_graph(books, paid, dated):
    # The variable for a receipt is its payer's issue date. Its offset
    # is exactly d for every comparison. Build these equalities once.
    off = list(accumulate(map(len, books), initial=0))
    base = [0] * off[-1]
    pins = {0: [], 7: []}
    edges = [[] for _ in base]
    degree = [0] * len(base)
    fixed = bytearray(len(base))
    checks = []
    for u in (0, 7, 1, 2, 3, 4, 5, 6):
        sponsor = u in pins
        if sponsor:
            assert len(dated[u]) == len(books[u])
        incoming = iter(paid[u])
        prior, was = None, False
        for i, op in enumerate(books[u]):
            receipt = op >= 3
            if receipt:
                r, v, s = next(incoming)
                assert r == i and books[v][s] < 3
                k = off[v] + s
            else:
                k = off[u] + i
            if sponsor:
                assert not fixed[k]
                fixed[k] = 1
                base[k] = dated[u][i]
                if receipt:
                    pins[u].append(k)
            if prior is not None:
                # date[k] >= date[prior] + gap + (was - receipt) * d
                weight = 1 + was - receipt
                if fixed[k]:
                    checks.append((prior, k, weight))
                else:
                    edges[prior].append((k, weight))
                    degree[k] += 1
            prior, was = k, receipt
        assert next(incoming, None) is None
    # With the two sponsor books pinned, all remaining dependencies
    # in these records are acyclic. Check coverage on each record.
    todo = [k for k, row in enumerate(edges) if row and not degree[k]]
    order = []
    for i in todo:
        for k, weight in edges[i]:
            order.append((i, k, weight))
            degree[k] -= 1
            if not degree[k] and edges[k]:
                todo.append(k)
    assert len(order) + len(checks) == len(base) - len(books)
    return base, pins, order, checks


def phase_region(books, paid, dated, hand):
    base, pins, order, checks = phase_graph(books, paid, dated)
    cases = [
        (d, x, y, 0)
        for d in (0, 500)
        for x in (500 + d, 1000 + d)
        for y in (2 * d if hand == 0 else 0, 2000)
    ]
    cases.append((200, 1000, 1000, 1))
    for d, x, y, gap in cases:
        times = base.copy()
        for u, phase in ((0, x), (7, y)):
            delta = phase - 1000 - d
            for k in pins[u]:
                times[k] += delta
        weights = gap - d, gap, gap + d
        # Each free issue takes its largest incoming bound. Its value is
        # final before any outgoing bound is read. Only pins can conflict.
        for i, k, w in order:
            lower = times[i] + weights[w]
            if lower > times[k]:
                times[k] = lower
        for i, k, w in checks:
            assert times[i] + weights[w] <= times[k]


def echo(dated, row, paid, books):
    # Reuse measured k,j,n and last dispatches, with the clock read independently.
    _, pair, _, _, m, source, _, _, views = row
    if not m:
        return
    home, far = (0, 7) if pair[0] == 21 else (7, 0)
    incoming, outgoing = views[0]
    k = 53 - incoming[2]
    j = bisect_left(outgoing, k) + 1
    n = bisect_left(incoming, j) + 1
    endpoints = []
    for u, r, v, s in ((home, k, far, j), (far, j, home, n)):
        start = paid[u][r - 1][0]
        t = dated[u][start]
        latest = max(D["options"](paid, u, r, v, s))
        work = [x for x in turns(books[u]) if x > start]
        endpoints.append((u, work[latest - 1], v, paid[v][s - 1][0]))
        if v == home:
            assert dated[u][work[0]] - t == (3000 if u else 5000)
    # Every duration is affine in the receipt position. Test both extremes.
    assert [next(t for t in books[u] if t < 3) for u in (0, 7)] == [0, 1]
    for x in (500, 1000, 1500):
        for y in (0, 1000, 2000):
            reading = {
                0: shift_receipts(dated[0], books[0], x - 1000),
                7: shift_receipts(dated[7], books[7], y - 1000),
            }
            total = sum(reading[v][r] - reading[u][i] for u, i, v, r in endpoints)
            assert total == 20000 + x + y + 6000 * int(source != pair[0])


def held():
    panel = run_path(str(ARMS / "twins/exchange/panel.py"))
    for pr, _, _, _, _, _, tests in panel["records"]():
        for first, (words, _) in zip((40, 19), tests, strict=True):
            yield "exchange", pr, tuple(map(bytes.fromhex, words)), first


def check():
    from itertools import chain

    certificate()
    success = Counter()
    fails = Counter()
    short = Counter()
    prior = set()
    new = set()
    trials = iter(B["load"]())
    for menu, pr, b, first in chain(panel(), held()):
        seen = new if menu == "exchange" else prior
        seen.add(b)
        paid = D["routes"](pr, b)
        a, z = (next(t for t in b[u] if t < 3) for u in (0, 7))
        r = next(r for r, v, i in paid[4] if v == 7)
        bit = {3: 1, 5: 0}[b[4][r]]
        assert bit == int(pr)
        start = 6000 * int(first == 19)
        dated = clocks(b, 5000 - 2000 * a + 500 * bit - start)
        phase_region(b, paid, dated, z)
        success[menu] += 1
        if menu == "exchange":
            continue
        if menu == "echo":
            row = next(trials)
            assert b == tuple(map(bytes.fromhex, row[7]))
            echo(dated, row, paid, b)
        for u, hand in ((0, a), (7, z)):
            if hand == 0 and R["short"](paid, [turns(book) for book in b], u):
                short[u] += 1
        old = clocks(b, 3000 + 1000 * (z - a) - start)
        try:
            R["witness"](b, paid, 200, 1, clocks=old)
        except AssertionError:
            # Reject only if even weak inequalities exceed a fixed date.
            try:
                R["witness"](b, paid, 200, 0, clocks=old)
            except AssertionError as conflict:
                _, _, date, bound, _ = conflict.args[0]
                assert date < bound
                fails[menu] += 1
            else:
                raise
    assert short[0] > 0 and short[7] > 0 and next(trials, None) is None
    print("Prompt returns when the working door is third", short)
    assert success == {
        "rotations": 360,
        "echo": 240,
        "original": 282,
        "lattice": 512,
        "donated": 162,
        "exchange": 3240,
    }
    assert fails == {"original": 8, "lattice": 64}
    assert (len(prior), len(new), len(prior & new), len(prior | new)) == (
        1488,
        3096,
        206,
        4378,
    )
    print(
        "Common region",
        success,
        "earlier conflicts",
        fails,
        "distinct books added",
        len(new - prior),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
