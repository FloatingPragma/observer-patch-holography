"""Late launch comparison with the same price and an unchanged signal reader."""

from collections import Counter
from itertools import groupby, pairwise
from hashlib import sha256
from gzip import decompress
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "capture.py"))
R = run_path(str(HERE / "return_path.py"))
FILES = {
    25: ("late", "edf7e2486bb86be6252016d5a036ad78ace5a73441059bc95de643844fd01926"),
    26: ("26", "159e73288d9dad9bd3cfa02482a6716b2250fa281f4916d67a1f161b79470ab7"),
    23: ("23", "3f1461466486277c76aa2b00b90076e0a37d08488b9a5cb418b23dafeeb0ef18"),
}
PLANS = ("-", "5", "6", "45", "56")


def rows(size):
    name, digest = FILES[size]
    raw = decompress((HERE / ("capture_" + name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    if "--repeat" in sys.argv:
        assert M["acquire"](late=True if size == 25 else size) == raw
    table = json.loads(raw)
    assert [row[:4] for row in table] == [
        [202, r, p, q] for r in (False, True) for p in (0, 1) for q in PLANS
    ]
    return table


def path(chart, books, start, route):
    j = start
    result = []
    for a, b in pairwise(route):
        page = books[a]
        _, hi = R["intake"](page, j)
        door = chart[a][0].index(b)
        end = hi
        while end < len(page) and page[end] < 3:
            end += 1
        assert page.count(door, hi, end) == 1
        pos = page.index(door, hi, end)
        m = page.count(door, 0, pos + 1)
        j = R["occurrence"](books[b], 3 + chart[b][1].index(a), m)
        result.append(m)
    return j, result


def check_route(chart, roles, books, plan, emitted, m):
    u, c, x, h, v, y, d, p, s, _, _ = roles

    def receive(a, n):
        return R["occurrence"](books[u], 3 + chart[u][1].index(a), n)

    for n, pair in zip(map(int, plan.strip("-")), emitted, strict=True):
        for (a, b), (i, j, xdoor, slot, debit, credit) in zip(
            ((x, h), (h, v)), pair, strict=True
        ):
            assert (
                (a, b) == (i, j)
                and chart[a][0][xdoor] == b
                and chart[b][1][slot - 3] == a
            )
            k = [j for j, q in enumerate(books[a]) if q < 3][debit - 1]
            z = [j for j, q in enumerate(books[b]) if q >= 3][credit - 1]
            assert books[a][k] == xdoor and books[b][z] == slot
            assert books[a].count(xdoor, 0, k + 1) == books[b].count(slot, 0, z + 1)
            if a == x:
                assert k + 1 - debit == 3 * n
                trigger = z
            else:
                assert k == trigger + 1
        t, links = path(chart, books, z, (v, y, d, c, u))
        assert links == [n + 2, n + 1, n + 2, n + 2]
        lo, hi = R["intake"](books[u], t)
        assert lo <= receive(s, n + 1) < hi
    for k in range(m, m + 4):
        t, links = path(chart, books, receive(p, k), (u, s, u, p, u))
        assert links == [k, k, k + 1, k + 1] and t == receive(p, k + 1)
    return receive(p, m + 4)


def verify():
    tables = [M["layout"](202, p) for p in (0, 1)]
    for size in FILES:
        totals = Counter()
        final = {}
        for _, rev, priority, plan, cuts, pages, emit in rows(size):
            chart, roles = tables[priority]
            u, c, x, h, v, y, d, p, s, ox, od = roles
            books = dict(zip(roles, map(bytes.fromhex, pages), strict=True))
            m = 8 if plan.endswith("6") else 7
            stop = check_route(chart, roles, books, plan, emit, m)
            seq = []
            for incoming, group in groupby(books[u][:stop], lambda t: t >= 3):
                if incoming:
                    names = [chart[u][1][j - 3] for j in group]
                    seq.extend((w, str(int(c in names))) for w in names if w in (p, s))
            assert [a for a, _ in seq] == [p, s] * (m + 3)
            target = "1010" if plan == "-" else "0011" if len(plan) == 1 else "0101"
            assert "".join(b for _, b in seq[-8:]) == target * 2
            assert [trial[0] for trial in cuts] == [9, 10, 11, 12]
            for k, pos, primary, extended in cuts:
                before = {w: books[w][:j] for w, j in zip(roles, pos, strict=True)}
                assert before[u].count(3 + chart[u][1].index(p)) == k
                if k == m + 4:
                    assert stop < len(before[u])
                cost, held, after = M["check_sale"](chart, roles, before, primary)
                assert all(held[w] == 0 for w in (x, d, c))
                assert [M["issues"](after[w]) for w in (x, d, c)] == [
                    3 * k,
                    3 * k + 2,
                    3 * k + 1,
                ]
                assert primary[0][-4][1][:2] == [c, u] and primary[0][-4][1][4:] == [
                    3 * k + 1,
                    3 * k,
                ]
                assert (
                    final.setdefault((rev, priority, k, "payer"), before[p])
                    == before[p]
                )
                stamp = tuple(
                    (a, b, j, n)
                    for _, (a, b, j, _, n, _) in primary[0]
                    if b not in (c, x, d)
                )
                assert final.setdefault((rev, priority, k), stamp) == stamp
                predicted = 2 - len(plan.strip("-"))
                miss = k == 12 and size < 26 and plan in ("5", "45", "56")
                assert cost.total() == predicted + int(miss)
                if miss:
                    assert cost[d] == 1
                if k == m + 4 and plan != "-":
                    totals[not miss] += 1
        print(size, totals)
        assert totals == ({True: 16} if size == 26 else {True: 12, False: 4})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
