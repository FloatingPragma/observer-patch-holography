"""Predict both sharp limits from 38's own price, using only outbound clocks."""

from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "threshold.py"))
F = T["F"]
D = F["D"]
SHA = "9c43272abd9b0d8d0a6e14a3c5295a8f9842eba52c5fa3e29729aebffe77509b"


def forecast(length, cost, n):
    # First and last local issues, first and last enclosing payments,
    # strict lower limit. Remove the shifts here, restore them at scoring.
    cut = length - 6 * n
    if cut in (17, 18):
        return ((19, 25, 14, 17, Q(3, 2)), (7, 9, 14, 17, Q(4, 3)))
    assert cut == 19
    if cost == 5:
        return ((14, 25, 11, 17, Q(11, 8)), (6, 9, 12, 17, Q(6, 5)))
    if cost == 2:
        return ((16, 25, 12, 16, Q(27, 16)), (6, 9, 12, 16, Q(3, 2)))
    assert cost in (3, 4)
    return ((14, 22, 11, 15, Q(3, 2)), (6, 8, 12, 15, Q(4, 3)))


def order(p, books):
    # 40 pays only 23 or collection. Its only receipts are from 23.
    assert all(v == 4 for _, v, _ in p[7])
    assert not any(v == 7 for u, book in enumerate(p) if u != 4 for _, v, _ in book)
    hub, peer = books[4], books[7]
    payments = [j for j, x in enumerate(peer) if x == 2]
    incoming = [i for i, v, _ in p[4] if v == 7]
    assert payments == [k for _, v, k in p[4] if v == 7]
    outgoing = [k for _, _, k in p[7]]
    assert outgoing == [i for i, x in enumerate(hub) if x == 0]
    after = [bisect_right(payments, i) + 1 for i, _, _ in p[7]]
    full = []
    direct = []
    for pos, op in enumerate(hub):
        if op >= 3:
            continue
        left = bisect_left(incoming, pos)
        j = bisect_left(outgoing, pos)
        right = after[j] if j < len(after) else None
        point = (left or None, right if right and right <= len(payments) else None)
        full.append(point)
        if op == 0:
            direct.append(point)
    return full, direct


def check():
    rows = T["read"]("outgoing.json.gz", SHA)
    expected = set(product(permutations((10, 38, 40)), (5, 12), range(3), range(5, 9)))
    standard = D["P"]["slots"](True)[23]
    seen = {}
    unique = set()
    for plan, (n, a, b, cuts, words, (y, x), (length, bill, pages)) in rows:
        expected.remove((tuple(plan), n, a, a + b))
        prediction = forecast(length, sum(bill), n)
        unique.add(tuple(words))
        books = list(map(bytes.fromhex, words))
        table = bytes.maketrans(
            bytes(range(3, 6)), bytes(3 + standard.index(v) for v in plan)
        )
        books[4] = books[4].translate(table)
        p = D["routes"](True, books)
        k = T["B"]["replay"](p)
        assert y == [z[4] for z in k[7][1:]] and x == [z[7] for z in k[4][1:]]
        assert cuts == [
            [i, i, p[3][i - 1][0] + 1, g] for i, g in ((7 + 3 * n, a), (8 + 3 * n, b))
        ]
        assert p[3][7 + 3 * n][0] < length <= p[3][8 + 3 * n][0]
        assert length == 17 + 6 * n + a
        cost = length - 6 * n - 9 - a - b
        assert bill == [0] * (6 - cost) + [1] * cost
        door = (2 + length - (8 + 3 * n)) % 3
        assert pages == {
            "38": bytes((door + i) % 3 for i in range(6)).hex(),
            "21": "0303",
            "23": bytes([3 + plan.index(38)] * 2).hex(),
        }
        both = order(p, books)
        assert seen.setdefault((n, a, b), both) == both
        for z, early, late, shift in zip(
            both,
            ((10, 14, 8, 11), (1, 3, 2, 6)),
            prediction,
            (6 * n, 2 * n),
            strict=True,
        ):
            i, j, g, h = early
            assert (z[i - 1][1], z[j - 1][0]) == (g, h)
            start, r, c, d, bound = late
            assert (z[start + shift - 1][0], z[r + shift - 1][1]) == (
                c + 4 * n,
                d + 4 * n,
            )
            assert (
                F["sharp"](z, (i, j - i, h - g), (start + shift, r - start, d - c))
                == bound
            )
    assert len(unique) == 144 and not expected and len(seen) == 24
    print("144 different eight-book records, two sharp limits each")
    print(
        "All outgoing brackets identical under six intake orders in each of 24 settings"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
