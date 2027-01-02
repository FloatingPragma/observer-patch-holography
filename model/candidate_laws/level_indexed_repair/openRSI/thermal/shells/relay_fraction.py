"""Recover the source scores from local relay budgets. See RELAY_FRACTION.md."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "crossed.py"))
S, D = C["S"], C["D"]
ARMS = ((8, 3, 19, 21, 38), (23, 10, 40, 38, 21))


def predict(p):
    """Other endpoint count divided by this endpoint count."""
    return (31 - 55 * p) / (3 * (1 - p))


def measure(words, rev, grants, complete=True):
    books = {u: S["event"](words, u) for u in D}
    net = {}
    for u, book in books.items():
        counts = [book.count(i) for i in range(3)]
        if complete:
            assert len(set(counts)) == 1
        net[u] = 2 * sum(counts) - len(book)
        assert net[u] == grants.get(u, 0)

    def paid(u, v):
        return books[u].count(D[u].index(v))

    def got(u, v):
        return S["received"](books[u], rev, u, v)

    raw, adjusted, flow = [], [], []
    for relay, source, end, mid, far in ARMS:
        # Raw fraction uses only the relay's signed entries.
        w = net[relay] + got(relay, source)
        back = paid(relay, source)
        raw.append(Q(w - back, w))
        extra = Q(3 * net[mid] + net[far], 8)
        adjusted.append(1 - back / (w + extra))

        # The other parties to the exchanges can account for these payments.
        assert paid(source, relay) == got(relay, source)
        assert got(source, relay) == back
        leaf = got(end, relay) - paid(end, relay)
        inner = got(mid, relay) - paid(mid, relay)
        assert w - back == leaf + inner
        flow.append(inner)
    ends = tuple(sum(k >= 3 for k in books[v]) for v in (19, 40))
    if complete:
        for (x, y), p in zip((ends, ends[::-1]), adjusted, strict=True):
            assert predict(p) == Q(y, x)
            assert (4 * p - 1) / 3 == C["P"]["score"]((x, y))
        assert predict(adjusted[0]) * predict(adjusted[1]) == 1
    return ends, tuple(raw), tuple(adjusted), tuple(flow)


def signed(x):
    return int(x > 0) - int(x < 0)


def contrast(a, b, c):
    return tuple((y - x) / (z - y) for x, y, z in zip(a, b, c, strict=True))


def triples(rev, rows):
    readings = []
    for (g, start, *laps), _ in rows:
        assert start == [121, 122] and len(laps) == 104
        words = [
            b"".join(bytes.fromhex(lap[0][i]) for lap in laps).hex()
            for i in range(len(D))
        ]
        grants = dict(zip(S["SITES"], (104 * x for x in g), strict=True))
        ends, raw, corrected, _ = measure(words, rev, grants)
        readings.append((ends, raw, corrected))
    assert len(readings) == 7
    ends, p, q = zip(*readings, strict=True)
    assert ends == tuple(
        (198 * 104, r * 104) for r in (150, 147, 147, 144, 144, 144, 144)
    )
    assert p[0] == q[0]
    assert p[1] == (Q(235, 433), Q(164, 311))
    assert p[2] == (Q(118, 217), Q(163, 310))
    assert q[1] == q[2] == (Q(211, 387), Q(1321, 2497))
    assert len(set(q[3:])) == 1
    assert contrast(q[0], q[1], q[3]) == (Q(581, 580), Q(111, 116))


def check():
    def archive(name):
        return C["READ"](HERE / (name + ".json.gz"), C["DIGESTS"][name])

    seven = C["READ"](HERE / "seven.json.gz", S["DIGEST"])
    for rev, (key, opening, rows), partial, (mixed, *cases) in zip(
        (False, True),
        archive("crossed"),
        archive("crossed_partial"),
        seven,
        strict=True,
    ):
        assert key == mixed == [rev, 0, 0, 0, 113, 118] and opening == [121, 122]
        table = {}
        directions = Counter()
        for g, words, marks in rows:
            if sum(g) != 1040:
                continue
            ends, p, q, flows = measure(
                words, rev, dict(zip(C["STATIONS"], g, strict=True))
            )
            assert ends == tuple(map(len, marks)) and p == q
            table[ends] = p
            left, right = ends
            assert (8 * flows[0], 8 * flows[1]) == (5 * left - right, 5 * right - left)
            directions[tuple(map(signed, flows))] += 1
        assert len(table) == 1327
        assert directions == Counter(
            {(1, 1): 1257, (-1, 1): 28, (1, -1): 28, (0, 1): 7, (1, 0): 7}
        )
        assert table[156, 156] == (Q(7, 13), Q(7, 13))
        assert table[156, 468] == (Q(11, 23), Q(5, 9))
        assert contrast(table[72, 552], table[312, 312], table[552, 72]) == (
            Q(157, 12),
            Q(12, 157),
        )
        (g, words, _), _ = partial
        assert g == [23, 1017, 0, 0]
        ends, p, q, _ = measure(
            words, rev, dict(zip(C["STATIONS"], g, strict=True)), complete=False
        )
        assert ends == (99, 213) and p == q == (Q(101, 199), Q(263, 476))
        assert predict(p[0]) != Q(213, 99) and predict(p[1]) != Q(99, 213)
        triples(rev, cases)
        print(
            "Reversed",
            rev,
            "1327 local comparisons, seven mixtures and a partial-turn miss.",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
