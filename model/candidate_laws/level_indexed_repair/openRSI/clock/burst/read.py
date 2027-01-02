"""Inspect the two paid comparisons on seed 1486. Run with python3 -IBS."""

from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

LAB = (
    Path(__file__).resolve().parents[3]
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch"
    / "transfer/list/click/arms/twins/exchange"
)
TIES = run_path(str(LAB / "ties.py"))
PANEL = run_path(str(LAB / "three_probes.py"))
FIT = TIES["FIT"]


def inspect(row):
    reverse, s, opening, command, n, bits, grants, raw, at19, at40, _ = row
    assert opening == command
    # Verify every grant, both reports and the three capacity stops.
    assert PANEL["read"](row, False)[0] == bits
    books = TIES["read"](row)  # positive payer, negative destination
    receipts = {u: [i for i, v in enumerate(q) if v > 0] for u, q in books.items()}
    j, k = 82 + 4 * s, 42 + 2 * s
    start = receipts[23][116 + 6 * s] + 1
    window = books[23][start : start + 4]
    assert window[0] == -40 and len(window) == 4
    z = int(all(v > 0 for v in window[1:]))
    assert z == int(bits[0]) == at19[0][k - 1] - (k - 2)
    i = receipts[19][k - 1]
    assert i == 3 * j + k - 1
    assert books[19][i - 3 : i + 4] == (-42, -42, -8, 8, -42, -42, -8)

    # The decisive orders are read without dates. Indices here start at zero.
    def order(u, first, normal):
        selected = receipts[u][first - 1 : first - 1 + len(normal)]
        assert selected == list(range(selected[0], selected[0] + len(normal)))
        expected = normal[::-1] if reverse else normal
        assert tuple(books[u][r] for r in selected) == expected

    order(23, 124 + 6 * s, (10, 38, 40))
    order(21, 64 + 3 * s, (8, 38))
    if row[1:6] == [0, 0, 0, 2, "111"]:
        assert i == 287 and at19[0][k - 1] == 41
        assert books[8][250:252] == (19, -21) and [8, 251, 1] in grants
        assert books[38][127:129] == (23, -21)
        assert receipts[21][63:65] == [127, 128]
        assert receipts[23][123:126] == [248, 249, 250]

    # Check the pilot account on the same books. Only this account supplies dates.
    predicted, reports, log, _, incoming, outgoing = FIT["forecast"](
        *row[:6], PANEL["plan"](*row[1:6])
    )
    assert predicted == raw and sorted(log) == sorted(grants)
    assert reports == {0: at19[0], 7: at40[0]}
    sent, heard = defaultdict(list), defaultdict(list)
    dates, stocks = {}, {}
    for h, u in enumerate(FIT["U"]):
        grants_at = {p: v for who, p, v in grants if who == u}
        balance = 601 if u in (19, 40) else 1
        if opening:
            balance += int(u == 3) - int(u == 10)
        x, y = iter(incoming[h]), iter(outgoing[h])
        dates[u], stocks[u] = [], []
        for p, v in enumerate(books[u]):
            balance += grants_at.get(p, 0)
            if v > 0:
                t = next(x)
                heard[v, u].append(t)
                balance += 1
            else:
                t = next(y)
                if v != -42:
                    sent[u, -v].append(t)
                balance -= 1
            assert balance >= 1
            dates[u].append(t - 4 * j)
            stocks[u].append(balance)
        assert next(x, None) is None and next(y, None) is None
    # Match by occurrence along every directed contact.
    assert sent.keys() == heard.keys()
    for link, times in sent.items():
        assert [t + 1 for t in times] == heard[link]
    assert dates[19][i - 1 : i + 4] == [-4, -1, 0, 0, 0]
    assert stocks[19][i] == 1 + 600 + k - 3 * j
    for h, turn, end in ((0, j + 1, 0), (7, j, -2)):
        assert len(outgoing[h]) == 600
        assert outgoing[h][3 * turn - 6 : 3 * turn] == [
            4 * j + shift for shift in (end - 4, end) for _ in range(3)
        ]

    # A local controller at 40 has no receipt between the two triples.
    assert [d for d in dates[40] if -6 <= d <= -2] == [-6] * 3 + [-2] * 3
    assert [d - 4 * j for d in incoming[7] if abs(d - 4 * j) < 10] == [-7, 1, 9]
    assert not any(who in (19, 40) for who, _, _ in grants)

    # Workers have no outstanding credit above reserve before these intakes.
    def after(u, last, expected):
        p = max(q for q, t in enumerate(dates[u]) if t == last)
        assert books[u][p] < 0 and stocks[u][p] == 1
        assert not any(who == u and pos == p + 1 for who, pos, _ in grants)
        segment = slice(p + 1, p + 1 + len(expected))
        assert list(zip(dates[u][segment], books[u][segment])) == expected

    after(8, -6, [(-3, 19), (-2, -19)])
    after(8, -2, [(1, 19), (2, -21)])
    after(38, -10, [(-3, 21), (-2, -23)])
    after(38, -2, [(1, 23), (2, -21)])
    at = (40, 38, 10) if reverse else (10, 38, 40)
    after(23, -4, [(-1, v) for v in at] + [(0, -38), (0, -40), (0, -10)])
    for u, first, d, size in ((23, 124 + 6 * s, -1, 3), (21, 64 + 3 * s, 3, 2)):
        selected = receipts[u][first - 1 : first - 1 + size]
        assert [dates[u][p] for p in selected] == [d] * size
    return (s, opening, n, bits[1:]), (reverse, z)


def main():
    rows = TIES["records"]()  # pinned digest, no simulator
    assert [tuple(row[:6]) for row in rows] == list(PANEL["cases"]())
    TIES["check"](rows)
    groups = defaultdict(list)
    for row in rows:
        if row[2] == row[3]:
            key, pair = inspect(row)
            groups[key].append(pair)
    assert len(groups) == 48
    expected = list(product((False, True), (0, 1)))
    assert all(sorted(g) == expected for g in groups.values())
    # Hold the chosen preparation fixed except for the first purchase bit.
    menu = {tuple(row[:6]): row for row in rows}
    for s, opening, n, bits in groups:
        k = 42 + 2 * s
        for priority in (False, True):
            a, b = [
                menu[priority, s, opening, opening, n, h + bits] for h in ("0", "1")
            ]
            assert a[7][0] == b[7][0] and a[7][7] == b[7][7]
            assert a[8][0][: k - 1] == b[8][0][: k - 1]
            assert a[8][0][k - 1] + 1 == b[8][0][k - 1]
            assert a[9] == b[9]
    print("48 bright and 48 matched blank priority pairs. Orders reverse at 23 and 21.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
