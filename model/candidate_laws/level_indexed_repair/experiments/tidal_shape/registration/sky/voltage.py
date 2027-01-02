"""Check when a closed change of drive gives a path-independent response."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "drives.py"))
U = A["T"]["U"]
EDGE = ((19, 8), (8, 21), (21, 38), (38, 23), (23, 10), (10, 3), (3, 8), (40, 23))
EXPECTED = dict(zip(U, (-4, -12, -3, 3, 12, 29, -29, 4), strict=True))
RECIPROCAL = dict(zip(U, (-10, -4, -1, 1, 4, 1, -1, 10), strict=True))
DIGEST = "ca4bda8fdc27a93df4b947952d74ed48e01a52a29d07ae732a393d43775070fc"


def decode(row, raw):
    clone = list(row)
    clone[7] = raw
    return A["MENU"]["BASE"]["decode"](clone)


def join(first, last):
    return {u: first[u] + last[u] for u in U}


def counts(books):
    paid = {u: Counter(-v for v in w if v < 0) for u, w in books.items()}
    heard = {u: Counter(v for v in w if v > 0) for u, w in books.items()}
    for u in U:
        assert len(books[u]) == paid[u].total() + heard[u].total()
        assert all(paid[u][v] == heard[v][u] for v in U)
    return paid, heard


def scan(row, extra):
    # All eight signed histories. The original cut precedes clearance.
    prefix = decode(row, row[7])
    paid, _ = counts(prefix)
    head = tuple((paid[u][v], paid[v][u]) for u, v in EDGE)
    tail = decode(row, extra[0])
    settled = join(prefix, tail)
    assert any(tail.values())
    _, _, a, c, _, _ = row[:6]
    funded = 10 if a == c else 3
    # The physical preparation opens 10 and admits its first unit at
    # 10 or 3. The latter route pays 10 before either sponsor starts.
    base = Counter({19: 600, 40: 600, 10: -a, 3: a})
    if a:
        assert prefix[3][0] == -10 and prefix[10][0] == 3
    T = A["T"]
    T["D"]["verify_log"](
        row[6], tuple(map(bytes.fromhex, row[7])), A["PANEL"]["orders"](*row[1:6])
    )
    for u, _, n in row[6]:
        base[u] += n
    orders = {u: tuple(-x for x in prefix[u] if x < 0)[:3] for u in U}
    trials = {}
    for dose, raw in zip((1, *A["DOSES"]), (None, *extra[1:5]), strict=True):
        books = settled if raw is None else join(settled, decode(row, raw))
        paid, heard = counts(books)
        loads = base.copy()
        loads[funded if dose > 1 else (3 if funded == 10 else 10)] += abs(dose - 1)
        for u, w in books.items():
            dest = tuple(-v for v in w if v < 0)
            order = orders[u]
            assert len(order) == 3 and all(
                v == order[i % 3] for i, v in enumerate(dest)
            )
            assert paid[u].total() - heard[u].total() == loads[u]
        trials[dose] = paid, heard
    echoes = {}
    for i, (dose, sponsor) in enumerate(
        ((103, 40), (103, 19), (104, 40), (104, 19)), 5
    ):
        after = decode(row, extra[i])
        paid, heard = counts(after)
        for u, w in after.items():
            step = trials[dose][0][u].total()
            doors = tuple(-v for v in w if v < 0)
            assert all(v == orders[u][(step + j) % 3] for j, v in enumerate(doors))
            assert paid[u].total() - heard[u].total() == 26 * (u == sponsor)
        echoes[dose, sponsor] = (paid, heard, after)
    for d in (103, 104):
        left, g, _ = echoes[d, 40]
        right, h, _ = echoes[d, 19]
        delta = {u: left[u].total() - right[u].total() for u in U}
        assert [g[u].total() - h[u].total() for u in (10, 3)] == [3, -3]
        assert all(delta[u] == 3 * RECIPROCAL[u] for u in U)
        for u in U:
            for v in set(orders[u]):
                assert left[u][v] - right[u][v] == orders[u].count(v) * RECIPROCAL[u]
    return head, orders, trials, echoes


def laps(orders, u, common):
    return 3 * common[u] - sum(common.get(v, 0) for v in orders[u])


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    trials = {}
    for row, extra in zip(A["PANEL"]["records"](), json.loads(raw), strict=True):
        assert len(extra) == 9
        p, s, a, c, e, f = row[:6]
        trials[p, s, a, e, f, a == c] = scan(row, extra)
    assert len(trials) == 288
    orders = next(iter(trials.values()))[1]
    for u in U:
        assert sorted(x for x in orders[u] if x != 42) == sorted(
            v for k in EDGE if u in k for v in k if u != v
        )
        assert laps(orders, u, EXPECTED) == 104 * ((u == 10) - (u == 3))
        assert laps(orders, u, RECIPROCAL) == 26 * ((u == 40) - (u == 19))
    assert sum(EXPECTED[u] * laps(orders, u, EXPECTED) for u in U) == 6032
    assert (
        26 * (EXPECTED[40] - EXPECTED[19])
        == 104 * (RECIPROCAL[10] - RECIPROCAL[3])
        == 208
    )
    echoes = Counter()
    stats = Counter()
    for key, (head, links, plus, ep) in trials.items():
        if not key[-1]:
            continue
        alt, other, minus, em = trials[key[:-1] + (False,)]
        assert links == other == orders
        assert [
            (u, v, x, y) for (u, v), x, y in zip(EDGE, head, alt, strict=True) if x != y
        ] == [(10, 3, (51, 51), (50, 51))]
        for d, sponsor in ep:
            left, _, w = ep[d, sponsor]
            right, _, z = em[d, sponsor]

            def first(t):
                return next((-v for v in t[10] if v < 0), None)

            echoes[d, sponsor, left == right, w == z, first(w), first(z)] += 1
        for d in plus:
            pay, get = plus[d]
            right, receive = minus[d]
            diffs = {u: pay[u].total() - right[u].total() for u in U}
            assert all(z % 3 == 0 for z in diffs.values()) == (d % 104 == 0)
            stats[d, tuple(diffs.values())] += 1
            if d % 104:
                continue
            for u in U:
                assert diffs[u] == 3 * EXPECTED[u] * (d // 104)
                for v in set(orders[u]):
                    assert pay[u][v] - right[u][v] == orders[u].count(v) * EXPECTED[
                        u
                    ] * (d // 104)
            assert [get[u].total() - receive[u].total() for u in (19, 40)] == [
                -12 * (d // 104),
                12 * (d // 104),
            ]
    assert echoes == Counter(
        {
            (d, sponsor, True, d == 104, 3, 3 if d == 104 else 23): 144
            for d in (103, 104)
            for sponsor in (40, 19)
        }
    )
    print("144 matched pairs, 576 sponsor comparisons, 288 first-door controls")
    assert stats == Counter(
        {
            (d, seq): 144
            for d, seq in (
                (0, (0,) * 8),
                (1, (0, 0, 0, 0, 0, 1, -1, 0)),
                (103, (-12, -36, -9, 9, 36, 86, -87, 12)),
                (104, tuple(3 * h for h in EXPECTED.values())),
                (-104, tuple(-3 * h for h in EXPECTED.values())),
            )
        }
    )


if __name__ == "__main__":
    check()
