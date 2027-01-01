"""Match signed issues across the causal past of a receipt at 40."""

from bisect import bisect_left
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dispatch.py"))
E = D["E"]
P = E["P"]
C = E["C"]
IDS = P["IDS"]
A = (0, 3, 6)
FORECAST = {
    (1, 1, 0): 2,
    (0, 2, 0): 2,
    (1, 0, 0): 2,
    (0, 1, 1): 2,
    (0, 2, 1): 2,
    (1, 1, 1): 4,
    (0, 0, 1): 4,
    (0, 1, 0): 4,
    (0, 0, 0): 4,
}


def past(paid, books):
    ends = [0] * 8
    pending = [0] * 8
    stock = [0] * 8
    sink = 0
    # Expand only the newly needed prefixes, backwards along paired transfers.
    for pos, _, _ in paid[7]:
        stack = [(7, pos + 1)]
        while stack:
            u, n = stack.pop()
            old = ends[u]
            if n <= old:
                continue
            for _, v, i in paid[u][
                bisect_left(paid[u], (old,)) : bisect_left(paid[u], (n,))
            ]:
                stack.append((v, i + 1))
            for x in books[u][old:n]:
                if x < 3:
                    v = P["NEAR"][u][x]
                    if v == 42:
                        sink += 1
                    else:
                        pending[IDS.index(v)] += 1
                    stock[u] -= 1
                else:
                    pending[u] -= 1
                    stock[u] += 1
            ends[u] = n
        assert min(pending) >= 0
        yield tuple(pending), tuple(stock), sink, tuple(ends)


def score(p):
    return FORECAST.get(tuple(p[i] for i in A))


def panel():
    totals = Counter()
    for pr, plan, pair, log, raw in C["load"]():
        books = tuple(bytes.fromhex(x) for x in raw)
        paid = D["routes"](pr, books)
        bits = C["payer"](books[7], 1)
        a, h = C["label"]((2, 6), plan)
        group = (
            "other"
            if a % 2 or h not in (0, 6)
            else "forward"
            if pair == [21, 10]
            else "controls"
        )
        for k, (p, _, _, _) in enumerate(past(paid, books)):
            t = (paid[7][k][0] - k) // 3
            i = (t - 1) % 64
            if not 24 <= i < 44:
                continue
            block = (t - 1) // 64
            b = bits[block * 64 + 24 : block * 64 + 44]
            assert b == b[:4] * 5
            truth = C["period"](b[:4])
            response = score(p)
            outcome = (
                "unknown"
                if response is None
                else "right"
                if response == truth
                else "wrong"
            )
            which = group, pr, block == 5
            totals[which, outcome] += 1

    for pr in (False, True):
        for group, extra, expected in [
            ("forward", False, (4440, 0, 0)),
            ("controls", False, (8880, 0, 0)),
            ("forward", True, (565, 130, 45)),
            ("controls", True, (1130, 260, 90)),
            ("other", False, (55680, 35530, 1310)),
            ("other", True, (9735, 5580, 105)),
        ]:
            actual = tuple(
                totals[(group, pr, extra), result]
                for result in ("right", "wrong", "unknown")
            )
            assert actual == expected
            print(group, "priority", int(pr), "solo", extra, actual)
    assert sum(totals.values()) == 3528 * 70


# Each side has eight copies. Integer solution of the balance equations.
LEFT = {
    (8, 8, 23, 23, 23, 23, 3, 3): 1,
    (21, 21, 21, 21, 21, 38, 10, 3): 1,
    (8, 8, 8, 8, 8, 8, 8, 23): 5,
    (8, 21, 23, 23, 23, 10, 10, 10): 1,
}
RIGHT = {
    (8, 8, 21, 21, 23, 23, 10, 10): 1,
    (8, 8, 38, 10, 10, 10, 10, 3): 1,
    (38, 38, 23, 23, 23, 23, 10, 10): 1,
    (21, 21, 21, 21, 38, 38, 3, 3): 5,
}


def certificate(data, pr):
    def basket(weights):
        total = Counter()
        f = 0
        words = []
        for plan, n in weights.items():
            local, p, hand, sink, price, word, period = data[pr, plan]
            f += n * (4 // period)
            words.extend([word] * n)
            total["price"] += price * n
            total["collected"] += sink * n
            for u, x, y, z in zip(IDS, local, p, hand, strict=True):
                total["local", u] += x * n
                total["outside", u] += y * n
                total["door", u, z] += n
        assert len(words) == 8
        return total, f, words

    a, x, first = basket(LEFT)
    b, y, second = basket(RIGHT)
    assert a == b and (x, y) == (10, 11)
    print(
        "Matched balances and door counts:",
        first,
        x,
        second,
        y,
        a["price"],
        a["collected"],
    )


def survey():
    data = {}
    equal = {}
    witness = {}
    sizes = Counter()
    patterns = Counter()
    for pr, plan, log, raw, front, shopping in E["load"]():
        books = tuple(bytes.fromhex(x) for x in raw)
        paid = D["routes"](pr, books)
        key = E["word"](books[0])
        replies = C["payer"](books[7], 1)[280:300]
        assert replies == replies[:4] * 5
        period = C["period"](replies[:4])
        assert period == E["FORECAST"][key][1]
        for k, (p, s, sink, ends) in enumerate(past(paid, books), 1):
            if k < 141:
                continue
            if k > 143:
                break
            fund = Counter(plan)
            for u, n in log:
                if ends[IDS.index(u)] > n:
                    fund[u] += 1
            assert sum(fund.values()) == 16
            local = tuple(
                1 + fund[u] + (1500 if u in (19, 40) else 0) + s[i]
                for i, u in enumerate(IDS)
            )
            assert sum(local) + sum(p) + sink == 3024
            price = shopping[k - 141]["price"]
            assert price == 1501 - local[7]
            p3 = tuple(p[i] for i in A)
            assert score(p) == period
            sizes[p3] += 1
            if k == 141:
                hands = tuple(
                    (P["FIRST"][j] + sum(x < 3 for x in b[:n])) % 3
                    for j, (b, n) in enumerate(zip(books, ends, strict=True))
                )
                data[pr, tuple(plan)] = (local, p, hands, sink, price, key, period)
                a = tuple(r["price"] for r in shopping)
                q = pr, a[0], a[2], sink, E["FORECAST"][key][0]
                equal.setdefault(q, {}).setdefault((period, a[1]), (key, plan))
            if plan in ([8, 8, 8, 21, 21, 21, 23, 10], [8, 8, 8, 38, 38, 23, 10, 10]):
                witness[pr, key, k] = (price, sink, local, p)
            patterns[p, period] += 1
    delta = {}
    for q, matched in equal.items():
        for (a, i), first in matched.items():
            for (b, j), second in matched.items():
                if a == 2 and b == 4:
                    delta.setdefault(i - j, (q, first, second))
    for pr in (False, True):
        certificate(data, pr)
    assert set(delta) == {-3, 3}
    assert sum(sizes.values()) == 846 and sizes.keys() == FORECAST.keys()
    for pr in (False, True):
        for k in (141, 143):
            x, y = (witness[pr, key, k] for key in ("2244", "2242"))
            assert x[:2] == y[:2] == (696 + 5 * (k - 141), 1396 + 10 * (k - 141))
            assert x[2][0] == y[2][0] and x[2][7] == y[2][7]
        assert tuple(witness[pr, key, 142][0] for key in ("2244", "2242")) == (701, 698)
    for i in range(1, 4):
        ans = []
        for m in combinations(range(8), i):
            found = {}
            for p, y in patterns:
                if found.setdefault(tuple(p[j] for j in m), y) != y:
                    break
            else:
                ans.append(m)
        assert ans == ([A] if i == 3 else [])
    print("All 846 cuts. Unique smallest set of recipients", tuple(IDS[i] for i in A))
    print("Opposite intermediate price differences", delta)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    survey()
    if "--all" in sys.argv:
        panel()
